// fpvDROID radio: the scan and the sweep of an adapter that streams 5 MS/s (the RTL8812EU on USB 2: Radio::narrow()).
//
// Such a step has no spectrum to look at: the chip folds the whole of its passband (+-8 MHz or so) into the 5 MHz of the
// stream. What it has is the power, and, for a video signal, the line that AliasUnwrap finds in it (alias_check.h). So the
// retunes are closer (a signal anywhere in a step's passband shows in it), a step says "video" or not and how loud, and
// the pilots are put together from the run of steps that saw the same signal: its place the power-weighted middle of the
// run (to within a few MHz, enough for the nearest standard channel, which is what the pilot is named and tuned by).
// No HDZero, no DJI, no Wi-Fi: only analog video is seen.
#pragma once
#include <cstdint>
#include <vector>

#include "alias_check.h"
#include "pilots.h"

namespace kp {

struct NarrowStep {
  double centre_hz = 0;  // the hardware centre of the step
  AliasCheck check;
};

struct NarrowScan {
  static constexpr double kStep = 10e6;  // the scan's retunes, a signal being heard 8 MHz either side of one
  static constexpr double kSweepStep = 5e6;  // the sweep's (the chip's grid)
  // The scan's steps (Hz): the analog bands, L1 5362 to E8 5945, with room either side.
  static std::vector<double> plan();
  // A pass of the sweep over lo..hi (kept inside the band picture).
  static std::vector<double> sweep_plan(double lo_hz, double hi_hz);
  // The pilots a scan's steps (in plan order) saw: each run of steps with video one pilot, or more where the power
  // dips between humps (two VTXs on neighbouring channels).
  static std::vector<Pilot> pilots(const std::vector<NarrowStep> &steps, int64_t now_ms);
};

}  // namespace kp
