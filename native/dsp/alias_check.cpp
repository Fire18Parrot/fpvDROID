#include "alias_check.h"

#include <algorithm>
#include <cmath>
#include <vector>

#include "alias_unwrap.h"

namespace kp {

AliasCheck check_video_alias(const std::complex<float> *x, size_t n, double fs) {
  AliasCheck r;
  if (n < 40000 || fs <= 0) return r;
  std::complex<double> mean = 0;
  for (size_t i = 0; i < n; i++) mean += std::complex<double>(x[i]);
  mean /= static_cast<double>(n);
  const float mr = static_cast<float>(mean.real()), mi = static_cast<float>(mean.imag());
  double power = 0;
  const float k = static_cast<float>(fs / (2 * M_PI) / 1e6);  // rad/sample -> MHz
  std::vector<float> d(n), gr(n), gi(n), u(n);
  float lr = x[0].real() - mr, li = x[0].imag() - mi;
  for (size_t i = 0; i < n; i++) {
    const float yr = x[i].real() - mr, yi = x[i].imag() - mi;
    power += static_cast<double>(yr) * yr + static_cast<double>(yi) * yi;
    gr[i] = yr * lr + yi * li;
    gi[i] = yi * lr - yr * li;
    d[i] = std::atan2(gi[i], gr[i]) * k;
    lr = yr;
    li = yi;
  }
  r.power_db = static_cast<float>(10 * std::log10(power / static_cast<double>(n) + 1e-12));
  AliasUnwrap au(static_cast<float>(fs / 1e6));
  for (size_t i = 0; i < n; i += 4096) au.run(&d[i], &gr[i], &gi[i], std::min<size_t>(4096, n - i), &u[i]);
  r.quality = au.quality();
  r.contrast = au.contrast();
  r.line_samples = au.line_samples();
  r.video = au.locked() && au.quality() >= kAliasVideoQuality && au.contrast() >= kAliasVideoContrast;
  if (r.video) r.std_name = au.line_samples() < 319.0 ? "NTSC" : "PAL";
  return r;
}

}  // namespace kp
