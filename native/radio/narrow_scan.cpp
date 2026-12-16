#include "narrow_scan.h"

#include <algorithm>
#include <cmath>

#include "spectrum.h"
#include "sweep.h"

namespace kp {

std::vector<double> NarrowScan::plan() {
  std::vector<double> p;
  for (double c = 5360e6; c <= 5950e6; c += kStep) p.push_back(c);
  return p;
}

std::vector<double> NarrowScan::sweep_plan(double lo_hz, double hi_hz) {
  const double lo = std::clamp(std::min(lo_hz, hi_hz), Sweep::kBandLo, Sweep::kBandHi);
  const double hi = std::clamp(std::max(lo_hz, hi_hz), Sweep::kBandLo, Sweep::kBandHi);
  std::vector<double> p;
  for (double c = std::round(lo / kSweepStep) * kSweepStep; p.empty() || c <= hi + kSweepStep / 2; c += kSweepStep)
    p.push_back(c);
  return p;
}

std::vector<Pilot> NarrowScan::pilots(const std::vector<NarrowStep> &steps, int64_t now_ms) {
  std::vector<Pilot> out;
  const size_t n = steps.size();
  if (n == 0) return out;
  // the floor: the quietest quarter's mean power, in dB (what a step with nothing in it reads)
  std::vector<float> pw;
  for (const auto &s : steps) pw.push_back(s.check.power_db);
  std::sort(pw.begin(), pw.end());
  const float floor_db = pw[pw.size() / 4];
  auto excess = [&](size_t i) { return std::max(0.f, steps[i].check.power_db - floor_db); };
  // the pilot of the steps [a, b): its place the middle of them weighted by their power over the floor
  auto emit = [&](size_t a, size_t b) {
    Pilot pl;
    double sw = 0, sx = 0, best_q = 0;
    const char *std_name = "?";
    float peak = 0;
    for (size_t m = a; m < b; m++) {
      const double w = std::pow(10.0, excess(m) / 10.0);
      sw += w;
      sx += w * steps[m].centre_hz;
      if (steps[m].check.quality > best_q) best_q = steps[m].check.quality, std_name = steps[m].check.std_name;
      peak = std::max(peak, excess(m));
    }
    pl.mhz = sx / sw / 1e6;
    pl.snr_db = peak;
    pl.lock = static_cast<float>(best_q);
    pl.std_name = std_name;
    pl.seen_ms = now_ms;
    out.push_back(pl);
  };
  size_t i = 0;
  while (i < n) {
    if (!steps[i].check.video) {
      i++;
      continue;
    }
    // a run of neighbouring steps with video
    size_t j = i + 1;
    while (j < n && steps[j].check.video && std::fabs(steps[j].centre_hz - steps[j - 1].centre_hz) < 1.5 * kStep) j++;
    // cut where the power dips 3 dB under both of the humps on either side of a step (two VTXs close together)
    size_t a = i;
    for (size_t k = i + 1; k + 1 < j; k++) {
      float pl_ = -1e9f, pr = -1e9f;
      for (size_t m = a; m < k; m++) pl_ = std::max(pl_, steps[m].check.power_db);
      for (size_t m = k + 1; m < j; m++) pr = std::max(pr, steps[m].check.power_db);
      if (steps[k].check.power_db < std::min(pl_, pr) - 3.f) {
        emit(a, k);
        a = k + 1;
      }
    }
    emit(a, j);
    i = j;
  }
  // a pilot is named, and put on its standard channel, where one is within reach of where it was found
  for (auto &pl : out) {
    if (const auto *ch = nearest_channel(pl.mhz)) {
      pl.name = ch->name;
      pl.mhz = ch->mhz;
    }
  }
  return out;
}

}  // namespace kp
