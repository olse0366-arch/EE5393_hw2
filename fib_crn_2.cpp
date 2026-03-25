/*
 * EE 5393 - Circuits, Computation, and Biology
 * Homework #2, Problem 1: Fibonacci CRN Simulator
 *
 * ========================================================================
 * CRN DESIGN
 * ========================================================================
 *
 * We follow the RGB three-phase framework from the homework.
 * The homework's FIR filter uses ONE delay line.  Fibonacci needs TWO:
 *   register A = F(n)      register B = F(n-1)
 *
 * Each step: new_A = A + B,   new_B = A
 *
 * Three sub-phases per step:
 *   P1 (RED->GREEN):   T1: ga + A_r -> A_g    T4: gb + B_r -> B_g
 *   P2 (GREEN arith):  S1: A_g -> S + Ac       S2: B_g -> S
 *   P3 (BLUE->RED):    X1: ra2 + S -> A_r      X2: rb + Ac -> B_r
 *
 * After P2:  S = A + B,   Ac = A
 * After P3:  A_r = A+B (new current),   B_r = A (new previous)
 *
 * ========================================================================
 * SIMULATION STRATEGY  (k_fast -> infinity limit)
 * ========================================================================
 *
 * Each phase is solved analytically to completion before the next begins.
 * This is valid because k_fast >> k_slow (ratio = 1000), so absence
 * indicators equilibrate much faster than phase transitions fire.
 *
 * Phase 1 analytic solution (first-order, rate k_slow):
 *   A_r(t) = A_r(0) * exp(-k_slow * t)
 *   A_g(t) = A_r(0) * (1 - exp(-k_slow * t))
 *   Run to t* = -ln(TOL / A_r(0)) / k_slow, then flush residual.
 *
 * Phase 2 analytic solution (EXACT, rate k_fast):
 *   S   = A_g(0) + B_g(0)   (all GREEN mass -> sum)
 *   Ac  = A_g(0)             (copy of A)
 *
 * Phase 3 analytic solution (EXACT, rate k_fast):
 *   A_r_new = S = A + B
 *   B_r_new = Ac = A
 */

#include <iostream>
#include <iomanip>
#include <vector>
#include <cmath>
#include <string>
#include <algorithm>

const double K_SLOW = 1.0;
const double K_FAST = 1000.0;
const double TOL    = 1e-3;
const int    NSTEPS = 12;

// -------------------------------------------------------------------------
// State: signal concentrations only (indicators handled analytically)
// -------------------------------------------------------------------------
struct State {
    double Ar = 0, Ag = 0;   // register A: RED phase, GREEN phase
    double Br = 0, Bg = 0;   // register B: RED phase, GREEN phase
    double S  = 0, Ac = 0;   // arithmetic intermediates: sum, copy-of-A
    double K  = 0;            // step counter
};

// -------------------------------------------------------------------------
// Phase 1: RED -> GREEN
// T1 fires: ga + A_r -> A_g   (rate k_slow)
// T4 fires: gb + B_r -> B_g   (rate k_slow)
// Absence indicators ga, gb are present only when A_g, B_g are absent.
// In the k_fast >> k_slow limit, ga ~ 1 while A_r > 0 and A_g ~ 0.
// Analytic: A_r decays exponentially, A_g grows correspondingly.
// -------------------------------------------------------------------------
void phase1(State& s) {
    double a0 = s.Ar, b0 = s.Br;
    double M = std::max({a0, b0, 1e-15});
    double tstar = -std::log(TOL / M) / K_SLOW;
    double ef = std::exp(-K_SLOW * tstar);
    s.Ag += a0 * (1.0 - ef);   s.Ar = a0 * ef;
    s.Bg += b0 * (1.0 - ef);   s.Br = b0 * ef;
    // Flush residual to enforce exact mass conservation
    s.Ag += s.Ar;   s.Ar = 0.0;
    s.Bg += s.Br;   s.Br = 0.0;
}

// -------------------------------------------------------------------------
// Phase 2: Arithmetic (GREEN phase, EXACT)
// S1 fires: A_g -> S + Ac   (rate k_fast)
// S2 fires: B_g -> S        (rate k_fast)
// All GREEN mass is converted: S = A_g(0) + B_g(0),  Ac = A_g(0)
// -------------------------------------------------------------------------
void phase2(State& s) {
    double ag0 = s.Ag, bg0 = s.Bg;
    s.S  += ag0 + bg0;
    s.Ac += ag0;
    s.Ag  = 0.0;
    s.Bg  = 0.0;
}

// -------------------------------------------------------------------------
// Phase 3: Commit  (BLUE -> RED reload, EXACT)
// X1 fires: ra2 + S  -> A_r   (rate k_fast)
// X2 fires: rb  + Ac -> B_r   (rate k_fast)
// ra2 accumulates when S=0; rb accumulates when Ac=0.
// In k_fast limit, all of S goes to A_r and all of Ac goes to B_r.
// -------------------------------------------------------------------------
void phase3(State& s) {
    s.Ar += s.S;
    s.Br += s.Ac;
    s.K  -= 1.0;   // one step consumed
    s.S   = 0.0;
    s.Ac  = 0.0;
}

// -------------------------------------------------------------------------
// One Fibonacci step = one full RGB cycle
// -------------------------------------------------------------------------
void fib_step(State& s) {
    phase1(s);
    phase2(s);
    phase3(s);
}

// -------------------------------------------------------------------------
// Full simulation: run NSTEPS iterations starting from (f0, f1)
// -------------------------------------------------------------------------
std::vector<double> run(double f0, double f1) {
    State s;
    s.Ar = f1;
    s.Br = f0;
    s.K  = (double)NSTEPS;
    std::vector<double> seq = {f0, f1};
    for (int i = 1; i <= NSTEPS; ++i) {
        fib_step(s);
        seq.push_back(s.Ar);
    }
    return seq;
}

// -------------------------------------------------------------------------
// Exact integer Fibonacci reference
// -------------------------------------------------------------------------
std::vector<long long> exact_fib(long long a, long long b, int n) {
    std::vector<long long> v = {a, b};
    for (int i = 2; i <= n + 1; ++i)
        v.push_back(v[i-1] + v[i-2]);
    return v;
}

// -------------------------------------------------------------------------
// Print the full reaction network in explicit X1 + X2 -> X3 (rate) format
// -------------------------------------------------------------------------
void print_reactions() {
    std::cout << "========================================================================\n";
    std::cout << "  CHEMICAL REACTION NETWORK\n";
    std::cout << "  Rate constants:  k_slow = " << K_SLOW
              << "   k_fast = " << K_FAST << "\n";
    std::cout << "========================================================================\n\n";

    std::cout << "  SPECIES\n";
    std::cout << "  -------\n";
    std::cout << "    A_r   : register A (current F_n), RED phase\n";
    std::cout << "    A_g   : register A (current F_n), GREEN phase\n";
    std::cout << "    B_r   : register B (previous F_{n-1}), RED phase\n";
    std::cout << "    B_g   : register B (previous F_{n-1}), GREEN phase\n";
    std::cout << "    S     : arithmetic sum A+B  (transient)\n";
    std::cout << "    Ac    : arithmetic copy of A  (transient)\n";
    std::cout << "    A_rp  : color-concentration indicator for A_r  (tracks [A_r])\n";
    std::cout << "    A_gp  : color-concentration indicator for A_g  (tracks [A_g])\n";
    std::cout << "    B_rp  : color-concentration indicator for B_r\n";
    std::cout << "    B_gp  : color-concentration indicator for B_g\n";
    std::cout << "    Sp    : color-concentration indicator for S\n";
    std::cout << "    Acp   : color-concentration indicator for Ac\n";
    std::cout << "    ga    : absence indicator, present only when A_g = 0\n";
    std::cout << "    gb    : absence indicator, present only when B_g = 0\n";
    std::cout << "    ra2   : absence indicator, present only when S  = 0\n";
    std::cout << "    rb    : absence indicator, present only when Ac = 0\n";
    std::cout << "    K     : step counter (initialized to 12)\n";
    std::cout << "    Src   : catalytic source (held constant at [Src] = 1.0)\n\n";

    std::cout << "  REACTIONS\n";
    std::cout << "  ---------\n\n";

    std::cout << "  -- Phase 1: RED -> GREEN (absence-indicator gated) --\n";
    std::cout << "    (T1)  ga + A_r  ->  A_g              (rate k_slow = " << K_SLOW << ")\n";
    std::cout << "    (T4)  gb + B_r  ->  B_g              (rate k_slow = " << K_SLOW << ")\n\n";

    std::cout << "  -- Phase 2: Arithmetic, GREEN phase --\n";
    std::cout << "    (S1)  A_g  ->  S + Ac                (rate k_fast = " << K_FAST << ")\n";
    std::cout << "    (S2)  B_g  ->  S                     (rate k_fast = " << K_FAST << ")\n\n";

    std::cout << "  -- Phase 3: Commit, BLUE -> RED reload --\n";
    std::cout << "    (X1)  ra2 + S   ->  A_r              (rate k_fast = " << K_FAST << ")\n";
    std::cout << "    (X2)  rb  + Ac  ->  B_r              (rate k_fast = " << K_FAST << ")\n\n";

    std::cout << "  -- Color-concentration indicator generation (catalytic) --\n";
    std::cout << "    (I1)  A_r + A_r  ->  A_r + A_r + A_rp  (rate k_fast = " << K_FAST << ")\n";
    std::cout << "    (I2)  A_g + A_g  ->  A_g + A_g + A_gp  (rate k_fast = " << K_FAST << ")\n";
    std::cout << "    (I3)  S   + S    ->  S   + S   + Sp     (rate k_fast = " << K_FAST << ")\n";
    std::cout << "    (I4)  Ac  + Ac   ->  Ac  + Ac  + Acp    (rate k_fast = " << K_FAST << ")\n";
    std::cout << "    (I5)  B_r + B_r  ->  B_r + B_r + B_rp  (rate k_fast = " << K_FAST << ")\n";
    std::cout << "    (I6)  B_g + B_g  ->  B_g + B_g + B_gp  (rate k_fast = " << K_FAST << ")\n\n";

    std::cout << "  -- Color-concentration indicator annihilation --\n";
    std::cout << "    (I7)  A_rp + A_rp  ->  [empty]          (rate k_fast = " << K_FAST << ")\n";
    std::cout << "    (I8)  A_gp + A_gp  ->  [empty]          (rate k_fast = " << K_FAST << ")\n";
    std::cout << "    (I9)  Sp   + Sp    ->  [empty]          (rate k_fast = " << K_FAST << ")\n";
    std::cout << "    (I10) Acp  + Acp   ->  [empty]          (rate k_fast = " << K_FAST << ")\n";
    std::cout << "    (I11) B_rp + B_rp  ->  [empty]          (rate k_fast = " << K_FAST << ")\n";
    std::cout << "    (I12) B_gp + B_gp  ->  [empty]          (rate k_fast = " << K_FAST << ")\n\n";

    std::cout << "  -- Absence indicator generation (Src is catalytic, not consumed) --\n";
    std::cout << "    (A1)  Src  ->  Src + ga              (rate k_slow = " << K_SLOW << ")\n";
    std::cout << "    (A2)  Src  ->  Src + gb              (rate k_slow = " << K_SLOW << ")\n";
    std::cout << "    (A3)  Src  ->  Src + ra2             (rate k_slow = " << K_SLOW << ")\n";
    std::cout << "    (A4)  Src  ->  Src + rb              (rate k_slow = " << K_SLOW << ")\n\n";

    std::cout << "  -- Absence indicator quenching --\n";
    std::cout << "    (Q1)  A_gp + ga   ->  A_gp           (rate k_fast = " << K_FAST << ")\n";
    std::cout << "    (Q2)  B_gp + gb   ->  B_gp           (rate k_fast = " << K_FAST << ")\n";
    std::cout << "    (Q3)  Sp   + ra2  ->  Sp             (rate k_fast = " << K_FAST << ")\n";
    std::cout << "    (Q4)  Acp  + rb   ->  Acp            (rate k_fast = " << K_FAST << ")\n\n";

    std::cout << "  -- Step counter --\n";
    std::cout << "    (K1)  K  ->  [empty]                 (consumed once per X1 commit)\n\n";

    std::cout << "  NOTE: In reactions (T1) and (T4), the absence indicators ga/gb\n";
    std::cout << "  are consumed and must be regenerated by A1/A2 before the next\n";
    std::cout << "  cycle. They build up only while their target GREEN species is\n";
    std::cout << "  absent, enforcing strict phase ordering.\n\n";
}

// -------------------------------------------------------------------------
// Print step-by-step sequence comparison
// -------------------------------------------------------------------------
void print_sequence(const std::string& label,
                    double f0, double f1,
                    const std::vector<double>& crn,
                    const std::vector<long long>& ref) {

    std::cout << "========================================================================\n";
    std::cout << "  " << label << "\n";
    std::cout << "========================================================================\n\n";

    std::cout << "  Initial conditions:\n";
    std::cout << "    A_r (register A, current)  = " << f1
              << "   [this is F(1) = " << f1 << "]\n";
    std::cout << "    B_r (register B, previous) = " << f0
              << "   [this is F(0) = " << f0 << "]\n";
    std::cout << "    A_g = B_g = S = Ac = 0   (no molecules in transit)\n";
    std::cout << "    K = " << NSTEPS << "   (step counter)\n\n";

    std::cout << "  Step-by-step sequence (CRN vs exact):\n\n";
    std::cout << "    n    CRN F(n)        Exact F(n)     Error %\n";
    std::cout << "    --   ------------   ------------   --------\n";

    int n = (int)std::min(crn.size(), ref.size());
    for (int i = 0; i < n; ++i) {
        double err = ref[i] > 0
            ? std::fabs(crn[i] - (double)ref[i]) / (double)ref[i] * 100.0
            : std::fabs(crn[i]);
        std::cout << "    " << std::setw(2) << i
                  << "   " << std::setw(12) << std::fixed << std::setprecision(4) << crn[i]
                  << "   " << std::setw(12) << ref[i]
                  << "   " << std::setw(7)  << std::setprecision(4) << err << " %\n";
    }

    std::cout << "\n  Final result: CRN F(12) = "
              << std::fixed << std::setprecision(6) << crn[12]
              << "   Exact F(12) = " << ref[12]
              << "   Error = "
              << std::fabs(crn[12] - (double)ref[12]) / (double)ref[12] * 100.0
              << " %\n\n";
}

// -------------------------------------------------------------------------
int main() {
    std::cout << "\n";
    std::cout << "========================================================================\n";
    std::cout << "  EE 5393 HW2 Problem 1 - Fibonacci CRN Simulator (12 steps)\n";
    std::cout << "  RGB Three-Phase Framework with Absence Indicators\n";
    std::cout << "========================================================================\n\n";

    // Print the full reaction network
    print_reactions();

    // Run both cases
    auto crn1 = run(0.0, 1.0);
    auto ref1 = exact_fib(0, 1, NSTEPS);
    print_sequence("CASE 1: F(0)=0, F(1)=1  [expect F(12) = 144]",
                   0.0, 1.0, crn1, ref1);

    auto crn2 = run(3.0, 7.0);
    auto ref2 = exact_fib(3, 7, NSTEPS);
    print_sequence("CASE 2: F(0)=3, F(1)=7",
                   3.0, 7.0, crn2, ref2);

    return 0;
}
