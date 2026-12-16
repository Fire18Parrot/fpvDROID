// fpvDROID: the discriminator for a stream too slow for the signal (the RTL8812EU on USB 2: 5 MS/s).
//
// An analog FPV transmitter is an FM signal ~17 MHz wide, and a USB 2 link carries 5 MS/s of the chip's samples. The
// chip does not low-pass those 5 MS/s: it takes every 16th sample of its 80 MS/s ring, so the whole 20 MHz of the
// channel folds into 5 MHz (aliasing). An FM signal has one frequency at any instant, so folding it is clean: the
// discriminator (the phase step from one sample to the next) reads that frequency modulo the sample rate, 5 MHz.
// The video, which swings the carrier ~12 MHz from sync tip to white, comes out wrapped two or three times.
//
// This puts the wraps back, a line at a time (so the output is a line late, 64 us). Each line is unwrapped along
// itself first (the signal moves less than 2.5 MHz between two samples, except at a hard edge: OSD text, the edge of
// something bright), and cut where a step is over 1.5 MHz, which may be an edge or a slip. Each piece then takes the
// multiple of 5 MHz that brings it level with the median of three references: the line above, the line above that, and
// a slow average of that place on the line over many lines. A piece votes with all its samples, so noise on a few of
// them cannot move it, and a patch that went wrong is outvoted by the lines round it where a per-sample vote would
// have carried it down the picture. (Pieces under six samples follow the piece before.)
// The votes agree on the picture but not on its absolute multiple, which can wander. So the picture's mean level over a
// line is held where it was: a line whose mean is a whole number of 5 MHz spans off the mean so far is shifted back.
// The line period it needs it finds by itself, from the wrap-proof phasor of each step (a step's phase is the same
// whichever multiple the sample is on): the lag of the strongest self-similarity, 300 to 340 samples, then tracked.
// No standard has to be told; NTSC (317.8 samples at 5 MS/s) and PAL (320) are told apart by it.
//
// Measured on an RTL8812EU watching an analog VTX (R8, 5917 MHz), a USB 2 capture at 5 MS/s: the picture is there, at
// a fraction of the horizontal detail, in grey (the colour subcarrier is past the stream's Nyquist), with the
// odd patch a multiple of 5 MHz off until the votes catch up. Not on a phone yet.
#pragma once
#include <cstddef>
#include <cstdint>
#include <vector>

namespace kp {

class AliasUnwrap {
public:
  // width: the span the discriminator wraps at (MHz), the sample rate: 5.
  explicit AliasUnwrap(float width_mhz);
  // d: the wrapped steps (MHz, [-width / 2, width / 2)), gr/gi: each step's phasor (the product of a sample and the
  // conjugate of the one before, normalised or not: it is normalised here). u: the unwrapped output.
  void run(const float *d, const float *gr, const float *gi, size_t n, float *u);
  // The stream lost `missed` samples before the next one (a dropped bank), or restarted (< 0: how many is not known).
  // The line being taken goes on at the place on the line the lost time would have brought it to, the part lost
  // standing as the slow average of that place, so that the next lines still vote against lines at their own columns
  // (taken on from where it was, the picture would be cut a fraction of a line off its references and the votes would
  // lose the picture for a hundred lines). After a restart there is nothing to go by: the references start over.
  void gap(int64_t missed);
  double line_samples() const { return _lf; }  // the line period found, in samples (0: not yet)
  bool locked() const { return _locked; }
  float quality() const { return _quality; }
  // How much the strongest lag stands out over the others' median, 0..1, as of the last search over all lags: a line has
  // sync pulses and edges at one lag; a bare carrier, or a picture of one flat grey, is alike at every lag (high quality,
  // no contrast).
  float contrast() const { return _contrast; }   // 0..1: how alike two lines are (the strongest lag's correlation)

private:
  static constexpr int kRing = 1024;           // a power of two, over the longest lag
  static constexpr int kCols = 352;            // places on a line
  static constexpr int kLagLo = 300, kLagHi = 340, kLags = kLagHi - kLagLo + 1;
  static constexpr int kStride = 4;            // the period's correlation is taken over every 4th step
  static constexpr int kWindow = 8192;         // ... a window of that many of them (kStride * kWindow samples)

  void estimate(bool wide);
  void line(int n);  // unwrap the n samples of _cur, a whole line, onto the output queue
  float _w;
  // the steps' phasors (a ring, for the period)
  std::vector<float> _gr, _gi;
  uint64_t _i = 0;                             // samples so far
  std::vector<float> _cur, _h, _tmp;           // the line being taken, unwrapped along itself, scratch
  int _n = 0;
  std::vector<float> _l1, _l2, _col;           // the lines before (finished), the slow average
  int _n1 = 0, _n2 = 0;
  bool _have_col = false;
  std::vector<float> _oq;                      // the output queue (a ring)
  size_t _oh = 0, _ot = 0;                     // head, tail (counts)
  double _lf = 0;                              // the line period (0: looking for it)
  double _ph = 0;                              // where on the line the sample now is
  bool _locked = false;
  float _quality = 0, _contrast = 0;
  int _weak = 0;
  // the correlation sums of the lags now looked at (all of them while looking, five round the period once found)
  double _cr[kLags] = {}, _cc[kLags] = {};
  int _lag0 = kLagLo, _nlags = kLags;
  int _winN = 0, _wins = 0;
  // the picture's mean: held where it was, in whole spans; the output's zero is where it began
  float _mref = 0, _base = 0;
  int _lines = 0;
  // The sync pulse as the anchor of a line's level: it is where it is on every line and as deep, whatever the picture
  // (the picture's mean is not: a bright window moves it past half a span and a whole line goes a span the wrong way,
  // black or white across the picture, and the lines after it vote with it). Found from the slow average: the stretch
  // of kSyncW places that is lowest and stands out of the rest.
  static constexpr int kSyncW = 16;
  void find_sync(int n);
  bool _sync_ok = false;
  int _s0 = 0, _sync_miss = 0;
  float _sref = 0;                             // the sync's level (the output's, before _base)
};

}  // namespace kp
