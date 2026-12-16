// kp_narrow_tests: the 5 MS/s adapter's scan (narrow_scan.h, alias_check.h): a video line found in the folded stream
// of a synthetic VTX and not in noise or a bare carrier, and the pilots made of the steps that saw it (ctest: "narrow").
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <random>
#include <vector>

#include "narrow_scan.h"

using namespace kp;
using cf = std::complex<float>;

static int g_checks = 0, g_failed = 0;
#define CHECK(c)                                                                  \
  do {                                                                            \
    g_checks++;                                                                   \
    if (!(c)) {                                                                   \
      g_failed++;                                                                 \
      std::fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__, __LINE__, #c);  \
    }                                                                             \
  } while (0)

// The picture's level, as alias_tests.cpp's, band-limited.
static double level(int n, double x, double line, double swing) {
  const double p = x / line;
  if (p < 0.075) return 0;
  const double pic = 0.25 + 0.55 * (0.5 + 0.5 * std::sin(2 * M_PI * (1.5 * p + 0.004 * n))) + 0.15 * std::sin(2 * M_PI * (6 * p) + 0.02 * n);
  const double fade = std::clamp((p - 0.15) / 0.05, 0.0, 1.0);
  return swing * (0.286 + 0.714 * std::clamp(pic, 0.0, 1.0) * fade);
}
static double level_slew(int n, double x, double line, double swing) {
  double s = 0;
  for (int k = -4; k <= 4; k++) s += level(n, std::fmod(x + k + line, line), line, swing);
  return s / 9;
}

// n samples at 5 MS/s of an FM carrier `off_mhz` off the centre: the video's levels as its frequency, or none (video
// false: the carrier alone), noise_rel of the carrier's amplitude as noise.
static std::vector<cf> iq(size_t n, bool video, double off_mhz, double line, double noise_rel, unsigned seed) {
  std::mt19937 g(seed);
  std::normal_distribution<float> N(0, 1);
  std::vector<cf> x(n);
  double phi = 0;
  for (size_t i = 0; i < n; i++) {
    const double f = off_mhz + (video ? level_slew(static_cast<int>(i / line), std::fmod(static_cast<double>(i), line), line, 8.5) - 3.0 : 0);
    phi += 2 * M_PI * f / 5.0;
    x[i] = cf(static_cast<float>(1000 * std::cos(phi) + 1000 * noise_rel * N(g)), static_cast<float>(1000 * std::sin(phi) + 1000 * noise_rel * N(g)));
  }
  return x;
}

int main() {
  const size_t n = 400000;
  {
    const auto a = check_video_alias(iq(n, true, 2.0, 317.78, 0.3, 1).data(), n, 5e6);
    std::printf("NTSC VTX: video %d %s q %.2f contrast %.2f line %.1f\n", a.video, a.std_name, a.quality, a.contrast, a.line_samples);
    CHECK(a.video);
    CHECK(std::string(a.std_name) == "NTSC");
    const auto p = check_video_alias(iq(n, true, -1.0, 320.0, 0.5, 2).data(), n, 5e6);
    std::printf("PAL VTX, noisier: video %d %s q %.2f contrast %.2f\n", p.video, p.std_name, p.quality, p.contrast);
    CHECK(p.video);
    CHECK(std::string(p.std_name) == "PAL");
    const auto c = check_video_alias(iq(n, false, 2.0, 317.78, 0.3, 3).data(), n, 5e6);
    std::printf("bare carrier: video %d q %.2f contrast %.2f\n", c.video, c.quality, c.contrast);
    CHECK(!c.video);
    std::mt19937 g(4);
    std::normal_distribution<float> N(0, 1000);
    std::vector<cf> z(n);
    for (auto &s : z) s = cf(N(g), N(g));
    const auto nz = check_video_alias(z.data(), n, 5e6);
    std::printf("noise: video %d q %.2f\n", nz.video, nz.quality);
    CHECK(!nz.video);
  }
  {
    // two VTXs: humps at 5760 (R4) and 5917 (R8) in a scan; and one hump
    auto step = [](double mhz, bool v, float pw) {
      NarrowStep s;
      s.centre_hz = mhz * 1e6;
      s.check.video = v;
      s.check.power_db = pw;
      s.check.quality = v ? 0.9f : 0.05f;
      s.check.std_name = v ? "NTSC" : "?";
      return s;
    };
    std::vector<NarrowStep> st;
    for (double m = 5360; m <= 5950; m += 10) {
      float pw = -30;
      bool v = false;
      for (double c : {5760.0, 5917.0}) {
        const double d = std::fabs(m - c);
        if (d <= 12) pw = std::max(pw, static_cast<float>(-30 + 12 - 0.5 * d)), v = true;
      }
      st.push_back(step(m, v, pw));
    }
    const auto pl = NarrowScan::pilots(st, 1000);
    for (const auto &p : pl) std::printf("pilot %.1f %s %s snr %.1f\n", p.mhz, p.name.c_str(), p.std_name.c_str(), p.snr_db);
    CHECK(pl.size() == 2);
    if (pl.size() == 2) {
      CHECK(std::fabs(pl[0].mhz - 5760) < 6);
      CHECK(std::fabs(pl[1].mhz - 5917) < 6);
      CHECK(pl[1].name == "R8");
    }
    // nothing: no pilots
    std::vector<NarrowStep> none;
    for (double m = 5360; m <= 5950; m += 10) none.push_back(step(m, false, -30));
    CHECK(NarrowScan::pilots(none, 1).empty());
  }
  {
    const auto plan = NarrowScan::plan();
    CHECK(plan.front() == 5360e6 && plan.back() <= 5950e6 && plan.size() == 60);
    const auto sw = NarrowScan::sweep_plan(5800e6, 5900e6);
    CHECK(sw.front() == 5800e6 && sw.back() >= 5900e6 && sw.size() == 21);
  }
  std::printf("%d checks, %d failed\n", g_checks, g_failed);
  return g_failed ? 1 : 0;
}
