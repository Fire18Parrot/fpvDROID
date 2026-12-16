// fpvDROID: is there analog video in a 5 MS/s capture? (The RTL8812EU's scan: a step cannot be seen in a spectrum, which
// is folded, so it is looked for by what only a video signal has: a line, as AliasUnwrap finds it.)
#pragma once
#include <complex>
#include <cstddef>

namespace kp {

struct AliasCheck {
  bool video = false;
  const char *std_name = "?";  // "NTSC" or "PAL" by the line period, when there is video
  float quality = 0;           // 0..1, how alike two lines are (AliasUnwrap::quality)
  float contrast = 0;          // 0..1, how much that stands out over the other lags (AliasUnwrap::contrast)
  double line_samples = 0;
  float power_db = -200;       // the capture's mean power with its DC taken out (dB, arbitrary reference)
};

// x: n samples at fs (5e6), whatever the carrier's place in the chip's passband: the discriminator's steps do not
// depend on it.
AliasCheck check_video_alias(const std::complex<float> *x, size_t n, double fs);

// What quality counts as a line (the steps of a capture with no signal, or a Wi-Fi one, stay well under).
constexpr float kAliasVideoQuality = 0.25f;
// ... and has to stand out over the other lags by this much (a bare carrier is alike at all of them).
constexpr float kAliasVideoContrast = 0.15f;

}  // namespace kp
