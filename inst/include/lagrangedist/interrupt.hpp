#ifndef LAGRANGEDIST_INTERRUPT_HPP
#define LAGRANGEDIST_INTERRUPT_HPP

#include <atomic>
#include <RcppArmadillo.h>

namespace lagrangedist {
namespace detail {

// User interrupts in long loops, also inside OpenMP regions. The R API may be called only by the main
// thread, so that thread polls and the others read a flag. Without an InterruptScope nothing is polled.
struct InterruptState {
  static std::atomic<bool>& flag() noexcept {
    static std::atomic<bool> f{false};
    return f;
  }
  static bool& polls() noexcept {
    static thread_local bool p = false;
    return p;
  }
  static unsigned& work() noexcept {
    static thread_local unsigned w = 0;
    return w;
  }
  static void check(void*) { R_CheckUserInterrupt(); }
};

// Records `units` of work, one unit being about one evaluation of a mass function, and returns TRUE once
// the user has interrupted. Polling every 2^16 units is every few milliseconds.
inline bool interrupted(unsigned units) noexcept {
  unsigned& w = InterruptState::work();
  if ((w += units) >= 65536u) {
    w = 0;
    // R_ToplevelExec contains the jump of the interrupt handler
    if (InterruptState::polls() && !InterruptState::flag().load(std::memory_order_relaxed) &&
        R_ToplevelExec(InterruptState::check, nullptr) == FALSE) {
      InterruptState::flag().store(true, std::memory_order_relaxed);
    }
  }
  return InterruptState::flag().load(std::memory_order_relaxed);
}

// To be created by the main thread before the loops of one exported function; finish() raises the
// interrupt in R after the parallel region has ended
class InterruptScope {
public:
  InterruptScope() noexcept {
    InterruptState::flag().store(false);
    InterruptState::polls() = true;
  }
  ~InterruptScope() { reset(); }
  InterruptScope(const InterruptScope&) = delete;
  InterruptScope& operator=(const InterruptScope&) = delete;
  void finish() const {
    const bool stop = InterruptState::flag().load();
    reset(); // a warning turned into an error would skip the destructor
    if (stop) throw Rcpp::internal::InterruptedException();
  }

private:
  static void reset() noexcept {
    InterruptState::polls() = false;
    InterruptState::flag().store(false);
  }
};

} // namespace detail
} // namespace lagrangedist

#endif // LAGRANGEDIST_INTERRUPT_HPP
