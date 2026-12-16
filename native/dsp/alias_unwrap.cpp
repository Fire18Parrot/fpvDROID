// fpvDROID: AliasUnwrap, see alias_unwrap.h.
#include "alias_unwrap.h"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace kp {

namespace {
constexpr float kEdge = 1.5f;    // a step over this (MHz) cuts the line: an edge, or a slip
constexpr int kMinPiece = 6;     // shorter pieces follow the one before them
constexpr size_t kOq = 4096;     // the output queue's size, a power of two over two lines
}  // namespace

AliasUnwrap::AliasUnwrap(float width_mhz)
    : _w(width_mhz), _gr(kRing, 1.f), _gi(kRing, 0.f), _cur(kCols, 0.f), _h(kCols, 0.f), _tmp(kCols, 0.f),
      _l1(kCols, 0.f), _l2(kCols, 0.f), _col(kCols, 0.f), _oq(kOq, 0.f) {}

void AliasUnwrap::estimate(bool wide) {
  const int n = _nlags;
  int b = 0;
  for (int k = 1; k < n; k++)
    if (_cr[k] > _cr[b]) b = k;
  const double norm = _winN > 0 ? 1.0 / _winN : 0;
  _quality = static_cast<float>(_cr[b] * norm);
  if (wide) {
    std::vector<double> sorted(_cr, _cr + n);
    std::nth_element(sorted.begin(), sorted.begin() + n / 2, sorted.end());
    const double med = sorted[static_cast<size_t>(n / 2)];
    _contrast = _cr[b] > 1e-9 ? static_cast<float>(std::clamp((_cr[b] - med) / _cr[b], 0.0, 1.0)) : 0.f;
  }
  double peak = _lag0 + b;
  if (b > 0 && b < n - 1) {
    // the correlation of a line's sync pulses and edges comes to a point, not a round top: the peak of the two straight
    // sides through the lag and its neighbours (a parabola reads it a quarter of a sample short)
    const double lo = _cr[b - 1], c = _cr[b], hi = _cr[b + 1];
    const double den = 2 * (c - std::min(lo, hi));
    if (den > 1e-9) peak += std::clamp((hi - lo) / den, -0.5, 0.5);
  }
  if (_quality < (wide ? 0.12f : 0.06f)) {  // no line to speak of (no signal, or a picture of noise)
    if (!wide && ++_weak >= 8) {            // ... for long: look for it again, everywhere
      _weak = 0;
      _locked = false;
      _lag0 = kLagLo;
      _nlags = kLags;
    }
  } else {
    _weak = 0;
    if (!_locked) {
      _lf = peak;
      _locked = true;
      _ph = 0;
      _n = 0;
      _n1 = _n2 = 0;
      _have_col = false;
      _lines = 0;
    } else {
      _lf += 0.3 * (peak - _lf);
    }
    // five lags round it from here on
    _lag0 = std::clamp(static_cast<int>(std::lround(_lf)) - 2, kLagLo, kLagHi - 4);
    _nlags = 5;
  }
  std::memset(_cr, 0, sizeof _cr);
  _winN = 0;
}

// One whole line of wrapped steps (_cur[0, n)) onto the output queue, unwrapped.
void AliasUnwrap::line(int n) {
  const float W = _w, invW = 1.0f / _w;
  const float *s = _cur.data();
  float *h = _h.data();
  // along the line, with the places where a step is large noted
  int cut[kCols + 1], nc = 0;
  cut[nc++] = 0;
  h[0] = s[0];
  for (int i = 1; i < n; i++) {
    float dl = s[i] - s[i - 1];
    dl -= W * std::floor(dl * invW + 0.5f);
    h[i] = h[i - 1] + dl;
    if (std::fabs(dl) > kEdge) cut[nc++] = i;
  }
  cut[nc] = n;
  // the references: the median of the line above, the one before it and the slow average, where they are all there
  float ref[kCols];
  const bool have_ref = _lines >= 1;
  if (have_ref) {
    for (int i = 0; i < n; i++) {
      const float a = _l1[std::min(i, _n1 - 1)];
      if (_lines >= 2 && _have_col) {
        const float b = _l2[std::min(i, _n2 - 1)], c = _col[i];
        ref[i] = std::max(std::min(a, b), std::min(std::max(a, b), c));
      } else {
        ref[i] = a;
      }
    }
  }
  float *u = h;  // the pieces are shifted in place
  float prev_k = 0;
  for (int j = 0; j < nc; j++) {
    const int i0 = cut[j], i1 = cut[j + 1];
    float k = prev_k;  // (a piece with no vote follows the one before it, the step at the cut being what it is)
    if (have_ref && i1 - i0 >= kMinPiece) {
      float *t = _tmp.data();
      for (int i = i0; i < i1; i++) t[i - i0] = ref[i] - h[i];
      float *mid = t + (i1 - i0) / 2;
      std::nth_element(t, mid, t + (i1 - i0));
      k = std::floor(*mid * invW + 0.5f);
    }
    if (k != 0.f)
      for (int i = i0; i < i1; i++) u[i] += k * W;
    prev_k = k;
  }
  // the line's level: by its sync where that is known (it is on the same level every line), else by the picture's mean
  float sum = 0;
  for (int i = 0; i < n; i++) sum += u[i];
  float mean = sum / static_cast<float>(n);
  bool anchored = false;
  if (_sync_ok && n > 2 * kSyncW) {
    // (the period is known to a fraction of a sample: the sync slides along the columns, a few in a hundred lines, so
    // it is looked for round where it was)
    float sm = 1e9f;
    int at = _s0;
    for (int d = -8; d <= 8; d++) {
      const int s = ((_s0 + d) % n + n) % n;
      float m = 0;
      for (int w = 0; w < kSyncW; w++) m += u[(s + w) % n];
      m /= kSyncW;
      if (m < sm) sm = m, at = s;
    }
    _s0 = at;
    const float k = std::floor((sm - _sref) * invW + 0.5f);
    if (k != 0.f) {
      for (int i = 0; i < n; i++) u[i] -= k * W;
      sm -= k * W;
      mean -= k * W;
    }
    if (std::fabs(sm - _sref) < 1.0f) _sref += (sm - _sref) * 0.05f;  // a slide is followed
    anchored = true;
  }
  if (_lines == 0) {
    if (anchored) {
      _mref = mean;  // (_base stays: the output's levels go on through a restart)
    } else {
      _mref = mean;
      _base = mean;
    }
  } else if (anchored) {
    _mref += (mean - _mref) * 0.0002f;
  } else {
    const float k = std::floor((mean - _mref) * invW + 0.5f);
    if (k != 0.f) {
      for (int i = 0; i < n; i++) u[i] -= k * W;
    } else {
      _mref += (mean - _mref) * 0.0002f;
    }
  }
  // the slow average of each place (it follows a picture within 1.5 MHz of it, and creeps after one beyond)
  float worst = 0;
  if (_have_col)
    for (int i = 0; i < n; i++) worst = std::max(worst, std::fabs(_col[i] - u[i]));
  const float r = !_have_col ? 1.f : worst < 1.5f ? 0.1f : 0.01f;
  for (int i = 0; i < n; i++) _col[i] += (u[i] - _col[i]) * r;
  _have_col = true;
  if (_lines >= 48 && (_lines & 31) == 0) find_sync(n);
  // the lines before
  std::swap(_l1, _l2);
  _n2 = _n1;
  std::memcpy(_l1.data(), u, static_cast<size_t>(n) * sizeof(float));
  _n1 = n;
  _lines++;
  // out, about the output's zero
  for (int i = 0; i < n; i++) _oq[(_ot++) & (kOq - 1)] = u[i] - _base;
}

// The sync pulse in the slow average: the kSyncW places (round the line) with the lowest mean, when they stand
// well under the line's median and the rest of the line has nothing like them.
void AliasUnwrap::find_sync(int n) {
  if (n < 4 * kSyncW) return;
  float best = 1e9f;
  int at = 0;
  for (int s = 0; s < n; s++) {
    float m = 0;
    for (int w = 0; w < kSyncW; w++) m += _col[(s + w) % n];
    m /= kSyncW;
    if (m < best) best = m, at = s;
  }
  float *t = _tmp.data();
  for (int i = 0; i < n; i++) t[i] = _col[i];
  std::nth_element(t, t + n / 2, t + n);
  const float med = t[n / 2];
  float other = 1e9f;  // the next lowest stretch, away from this one
  for (int s = 0; s < n; s++) {
    const int d = std::min((s - at + n) % n, (at - s + n) % n);
    if (d < 3 * kSyncW) continue;
    float m = 0;
    for (int w = 0; w < kSyncW; w++) m += _col[(s + w) % n];
    other = std::min(other, m / kSyncW);
  }
  const bool sure = med - best > 1.0f && other - best > 0.6f;
  if (sure) {
    _sync_miss = 0;
    if (!_sync_ok) _sref = best;
    else if (std::min((at - _s0 + n) % n, (_s0 - at + n) % n) > 4) _sref = best;  // it has moved: the level is the new place's
    _s0 = at;
    _sync_ok = true;
  } else if (++_sync_miss >= 4) {
    _sync_ok = false;
  }
}

void AliasUnwrap::gap(int64_t missed) {
  if (!_locked) return;
  if (missed < 0 || !_have_col) {
    _ph = 0;
    _n = 0;
    _n1 = _n2 = 0;
    _have_col = false;
    _lines = 0;
    return;
  }
  const double p = std::fmod(_ph + static_cast<double>(missed), _lf);
  const int at = std::clamp(static_cast<int>(p), 0, kCols - 1);
  for (int i = 0; i < at; i++) _cur[i] = _col[i];
  _n = at;
  _ph = p;
}

void AliasUnwrap::run(const float *d, const float *gr, const float *gi, size_t n, float *u) {
  constexpr uint64_t mask = kRing - 1;
  for (size_t k = 0; k < n; k++, _i++) {
    // the step's phasor, normalised
    const float r = gr[k], q = gi[k];
    const float inv = 1.0f / std::sqrt(r * r + q * q + 1e-20f);
    const float xr = r * inv, xi = q * inv;
    const uint64_t pos = _i & mask;
    _gr[pos] = xr;
    _gi[pos] = xi;

    // the line period: the real part of each step times the conjugate of the one a lag before, over every
    // kStride-th step
    if (_i >= static_cast<uint64_t>(kLagHi) && (_i % kStride) == 0) {
      for (int l = 0; l < _nlags; l++) {
        const uint64_t past = (_i - static_cast<uint64_t>(_lag0 + l)) & mask;
        _cr[l] += xr * _gr[past] + xi * _gi[past];
      }
      if (++_winN >= kWindow) estimate(!_locked);
    }

    // the line being taken
    if (_locked) {
      if (_n < kCols) _cur[_n++] = d[k];
      _ph += 1.0;
      if (_ph >= _lf) {
        _ph -= _lf;
        if (_n >= kLagLo / 2) line(_n);
        _n = 0;
      }
    }
    // a line late: zero until the first is done
    u[k] = _ot > _oh ? _oq[(_oh++) & (kOq - 1)] : 0.f;
  }
}

}  // namespace kp
