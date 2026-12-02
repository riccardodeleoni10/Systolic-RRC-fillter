#include <ap_fixed.h>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <vector>

// Tipi allineati al DUT (RRC_polyphase.cpp)
namespace rrc_systolic_detail {
typedef ap_fixed<14, 5>                 data_t;
typedef ap_fixed<15, 6>                 sum_t;
typedef ap_fixed<16, 1>                 tap_t;
typedef ap_fixed<31, 7>                 mul_t;
typedef ap_fixed<14, 5, AP_RND, AP_SAT> out_t;
} // namespace rrc_systolic_detail

// Dichiarazione della funzione top-level sintetizzabile in RRC_polyphase.cpp
void rrc_polyphase_systolic_top(
    rrc_systolic_detail::data_t x_e,
    rrc_systolic_detail::data_t x_o,
    rrc_systolic_detail::out_t &y_e,
    rrc_systolic_detail::out_t &y_o
);

namespace {

using rrc_systolic_detail::data_t;
using rrc_systolic_detail::mul_t;
using rrc_systolic_detail::out_t;
using rrc_systolic_detail::sum_t;
using rrc_systolic_detail::tap_t;

constexpr int    SPAN          = 6;
constexpr int    SPS           = 2;
constexpr int    N_TAPS        = SPAN * SPS + 1; // 13 tap
constexpr double ALPHA         = 0.35;
constexpr double PI            = 3.141592653589793238462643383279502884;
constexpr int    TOTAL_LATENCY = 9;              // P0 (4) + P1 (3) + 2
constexpr int    FLUSH_CYCLES  = 24;

typedef ap_fixed<34, 10> acc_t;

// Calcola i 13 coefficienti RRC ideali (energia unitaria, come MATLAB rcosdesign(0.35, 6, 2, 'sqrt'))
// e li quantizza nel formato fixed-point tap_t (Q1.15).
void build_golden_coeffs(double h_dbl[N_TAPS], tap_t h_q[N_TAPS]) {
    double energy = 0.0;
    for (int k = 0; k < N_TAPS; k++) {
        const double t = (double(k) - double(SPAN)) / double(SPS);
        double val = 0.0;
        if (std::fabs(t) < 1e-12) {
            val = 1.0 - ALPHA + (4.0 * ALPHA / PI);
        } else if (std::fabs(std::fabs(4.0 * ALPHA * t) - 1.0) < 1e-12) {
            const double arg = PI / (4.0 * ALPHA);
            val = (ALPHA / std::sqrt(2.0)) * (
                (1.0 + 2.0 / PI) * std::sin(arg) +
                (1.0 - 2.0 / PI) * std::cos(arg)
            );
        } else {
            const double num = std::sin(PI * t * (1.0 - ALPHA)) +
                               4.0 * ALPHA * t * std::cos(PI * t * (1.0 + ALPHA));
            const double den = PI * t * (1.0 - (4.0 * ALPHA * t) * (4.0 * ALPHA * t));
            val = num / den;
        }
        h_dbl[k] = val;
        energy += val * val;
    }

    const double inv_norm = 1.0 / std::sqrt(energy);
    for (int k = 0; k < N_TAPS; k++) {
        h_dbl[k] *= inv_norm;
        h_q[k] = tap_t(h_dbl[k]);
    }
}

// Modello Golden a forma diretta (singolo flusso seriale a 2*Fs) bit-exact con la precisione del DUT
class DirectFormGoldenRRC {
public:
    explicit DirectFormGoldenRRC(const tap_t coeffs[N_TAPS]) {
        for (int i = 0; i < N_TAPS; i++) {
            h[i] = coeffs[i];
        }
        reset();
    }

    void reset() {
        for (int i = 0; i < N_TAPS; i++) {
            sr[i] = 0;
        }
    }

    out_t step_sample(data_t x) {
        for (int i = N_TAPS - 1; i > 0; i--) {
            sr[i] = sr[i - 1];
        }
        sr[0] = x;

        acc_t acc = 0;
        for (int i = 0; i < SPAN; i++) {
            sum_t pre  = sum_t(sr[i]) + sum_t(sr[N_TAPS - 1 - i]);
            mul_t prod = pre * h[i];
            acc += acc_t(prod);
        }
        acc += acc_t(mul_t(sum_t(sr[SPAN]) * h[SPAN]));
        return out_t(acc);
    }

    void step_pair(data_t x_e, data_t x_o, out_t &y_e, out_t &y_o) {
        y_e = step_sample(x_e);
        y_o = step_sample(x_o);
    }

private:
    tap_t  h[N_TAPS];
    data_t sr[N_TAPS];
};

// Svuota tutti i registri interni del DUT con coppie nulle
void flush_dut() {
    out_t ye, yo;
    for (int i = 0; i < FLUSH_CYCLES; i++) {
        rrc_polyphase_systolic_top(data_t(0), data_t(0), ye, yo);
    }
}

} // namespace

int main() {
    double h_dbl[N_TAPS];
    tap_t  h_q[N_TAPS];
    build_golden_coeffs(h_dbl, h_q);

    DirectFormGoldenRRC golden(h_q);

    std::cout << "==============================================================\n";
    std::cout << "  RRC Polyphase 2-Parallel Systolic FIR - Verification Suite  \n";
    std::cout << "  SPAN=" << SPAN << " symbols, SPS=" << SPS
              << ", ALPHA=" << ALPHA << ", TAPS=" << N_TAPS
              << ", LATENCY=" << TOTAL_LATENCY << " clk\n";
    std::cout << "==============================================================\n";

    // Stampa tabella coefficienti e verifica energia unitaria
    double q_energy = 0.0;
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "Quantized RRC coefficients (Q1.15):\n";
    for (int k = 0; k < N_TAPS; k++) {
        double v = double(h_q[k]);
        q_energy += v * v;
        std::cout << "  h[" << std::setw(2) << k << "] = " << std::setw(10) << v
                  << "  (ideal = " << std::setw(10) << h_dbl[k] << ")\n";
    }
    std::cout << "Filter energy sum(h_q^2) = " << q_energy << "\n\n";

    // ------------------------------------------------------------------
    // TEST 1: Risposta all'impulso sul campione pari x[0] = 1.0
    // ------------------------------------------------------------------
    {
        flush_dut();
        golden.reset();

        constexpr int N_CYC = 24;
        out_t dut_ye[N_CYC], dut_yo[N_CYC];
        out_t ref_ye[N_CYC], ref_yo[N_CYC];

        for (int k = 0; k < N_CYC; k++) {
            data_t xe = (k == 0) ? data_t(1.0) : data_t(0.0);
            data_t xo = data_t(0.0);
            rrc_polyphase_systolic_top(xe, xo, dut_ye[k], dut_yo[k]);
            golden.step_pair(xe, xo, ref_ye[k], ref_yo[k]);
        }

        int errs = 0;
        for (int k = 0; k < N_CYC - TOTAL_LATENCY; k++) {
            if (dut_ye[k + TOTAL_LATENCY] != ref_ye[k] ||
                dut_yo[k + TOTAL_LATENCY] != ref_yo[k]) {
                std::cerr << "[FAIL][TEST 1] k=" << k
                          << " DUT=(" << dut_ye[k + TOTAL_LATENCY] << "," << dut_yo[k + TOTAL_LATENCY] << ")"
                          << " REF=(" << ref_ye[k] << "," << ref_yo[k] << ")\n";
                errs++;
            }
        }
        std::cout << "[TEST 1] Even-phase impulse response (x[0]=1):   "
                  << (errs == 0 ? "PASS" : "FAIL") << " (errors=" << errs << ")\n";
        if (errs) return 1;
    }

    // ------------------------------------------------------------------
    // TEST 2: Risposta all'impulso sul campione dispari x[1] = 1.0
    // ------------------------------------------------------------------
    {
        flush_dut();
        golden.reset();

        constexpr int N_CYC = 24;
        out_t dut_ye[N_CYC], dut_yo[N_CYC];
        out_t ref_ye[N_CYC], ref_yo[N_CYC];

        for (int k = 0; k < N_CYC; k++) {
            data_t xe = data_t(0.0);
            data_t xo = (k == 0) ? data_t(1.0) : data_t(0.0);
            rrc_polyphase_systolic_top(xe, xo, dut_ye[k], dut_yo[k]);
            golden.step_pair(xe, xo, ref_ye[k], ref_yo[k]);
        }

        int errs = 0;
        for (int k = 0; k < N_CYC - TOTAL_LATENCY; k++) {
            if (dut_ye[k + TOTAL_LATENCY] != ref_ye[k] ||
                dut_yo[k + TOTAL_LATENCY] != ref_yo[k]) {
                std::cerr << "[FAIL][TEST 2] k=" << k
                          << " DUT=(" << dut_ye[k + TOTAL_LATENCY] << "," << dut_yo[k + TOTAL_LATENCY] << ")"
                          << " REF=(" << ref_ye[k] << "," << ref_yo[k] << ")\n";
                errs++;
            }
        }
        std::cout << "[TEST 2] Odd-phase impulse response  (x[1]=1):   "
                  << (errs == 0 ? "PASS" : "FAIL") << " (errors=" << errs << ")\n";
        if (errs) return 1;
    }

    // ------------------------------------------------------------------
    // TEST 3: Verifica proprietà Nyquist Zero-ISI (cascata TX RRC + RX RRC)
    // ------------------------------------------------------------------
    {
        flush_dut();

        // Passo 1 (TX RRC): genera risposta all'impulso del DUT
        constexpr int N_CYC = 32;
        std::vector<out_t> tx_ye(N_CYC), tx_yo(N_CYC);
        for (int k = 0; k < N_CYC; k++) {
            data_t xe = (k == 0) ? data_t(1.0) : data_t(0.0);
            data_t xo = data_t(0.0);
            rrc_polyphase_systolic_top(xe, xo, tx_ye[k], tx_yo[k]);
        }

        // Passo 2 (RX RRC): filtra l'uscita TX nello stesso filtro -> impulso Raised Cosine
        flush_dut();
        std::vector<out_t> rx_ye(N_CYC), rx_yo(N_CYC);
        for (int k = 0; k < N_CYC; k++) {
            data_t xe = (k + TOTAL_LATENCY < N_CYC) ? data_t(tx_ye[k + TOTAL_LATENCY]) : data_t(0.0);
            data_t xo = (k + TOTAL_LATENCY < N_CYC) ? data_t(tx_yo[k + TOTAL_LATENCY]) : data_t(0.0);
            rrc_polyphase_systolic_top(xe, xo, rx_ye[k], rx_yo[k]);
        }

        // Il picco del Raised Cosine (2*SPAN = 12) cade al campione pari k_sym = 6 -> y_e[6 + TOTAL_LATENCY]
        double peak = double(rx_ye[SPAN + TOTAL_LATENCY]);
        double max_isi = 0.0;
        for (int k = 0; k <= 2 * SPAN; k++) {
            if (k == SPAN) continue;
            double v = std::fabs(double(rx_ye[k + TOTAL_LATENCY]));
            if (v > max_isi) max_isi = v;
        }
        bool ok = (std::fabs(peak - 1.0) < 0.02) && (max_isi < 0.02);
        std::cout << "[TEST 3] Cascaded RRC->RC Zero-ISI check:        "
                  << (ok ? "PASS" : "FAIL")
                  << " (peak=" << peak << ", max_ISI=" << max_isi << ")\n";
        if (!ok) return 1;
    }

    // ------------------------------------------------------------------
    // TEST 4: 1024 coppie pseudo-casuali bit-exact (inclusa saturazione)
    // ------------------------------------------------------------------
    {
        flush_dut();
        golden.reset();

        constexpr int N_PAIRS = 1024;
        std::vector<out_t> dut_ye(N_PAIRS + TOTAL_LATENCY), dut_yo(N_PAIRS + TOTAL_LATENCY);
        std::vector<out_t> ref_ye(N_PAIRS + TOTAL_LATENCY), ref_yo(N_PAIRS + TOTAL_LATENCY);

        std::srand(12345);
        for (int k = 0; k < N_PAIRS + TOTAL_LATENCY; k++) {
            double ve = (k < N_PAIRS) ? ((double(std::rand()) / RAND_MAX) * 28.0 - 14.0) : 0.0;
            double vo = (k < N_PAIRS) ? ((double(std::rand()) / RAND_MAX) * 28.0 - 14.0) : 0.0;
            data_t xe = data_t(ve);
            data_t xo = data_t(vo);

            rrc_polyphase_systolic_top(xe, xo, dut_ye[k], dut_yo[k]);
            golden.step_pair(xe, xo, ref_ye[k], ref_yo[k]);
        }

        int errs = 0;
        for (int k = 0; k < N_PAIRS; k++) {
            if (dut_ye[k + TOTAL_LATENCY] != ref_ye[k] ||
                dut_yo[k + TOTAL_LATENCY] != ref_yo[k]) {
                if (errs < 10) {
                    std::cerr << "[FAIL][TEST 4] k=" << k
                              << " DUT=(" << dut_ye[k + TOTAL_LATENCY] << "," << dut_yo[k + TOTAL_LATENCY] << ")"
                              << " REF=(" << ref_ye[k] << "," << ref_yo[k] << ")\n";
                }
                errs++;
            }
        }
        std::cout << "[TEST 4] 1024 random pairs bit-exact check:      "
                  << (errs == 0 ? "PASS" : "FAIL") << " (errors=" << errs << ")\n";
        if (errs) return 1;
    }

    std::cout << "\nALL VERIFICATION TESTS PASSED (0 ERRORS)!\n";
    return 0;
}
