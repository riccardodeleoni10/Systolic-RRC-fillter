#include <ap_fixed.h>

namespace rrc_systolic_detail {

typedef ap_fixed<14, 5>               data_t;
typedef ap_fixed<15, 6>               sum_t;
typedef ap_fixed<16, 1>               tap_t;
typedef ap_fixed<31, 7>               mul_t;
typedef ap_fixed<14, 5, AP_RND, AP_SAT> out_t;

constexpr double PI = 3.141592653589793238462643383279502884;

constexpr double c_abs(double x) {
    return (x < 0.0) ? -x : x;
}

constexpr double c_sqrt(double x) {
    if (x <= 0.0) return 0.0;
    double g = (x > 1.0) ? x : 1.0;
    for (int i = 0; i < 40; i++) {
        g = 0.5 * (g + x / g);
    }
    return g;
}

constexpr double wrap_pi(double x) {
    const double two_pi = 2.0 * PI;
    while (x >  PI) x -= two_pi;
    while (x < -PI) x += two_pi;
    return x;
}

constexpr double c_sin(double x) {
    x = wrap_pi(x);
    double term = x;
    double sum  = x;
    const double x2 = x * x;
    for (int k = 1; k <= 14; k++) {
        term = -term * x2 / ((2 * k) * (2 * k + 1));
        sum += term;
    }
    return sum;
}

constexpr double c_cos(double x) {
    x = wrap_pi(x);
    double term = 1.0;
    double sum  = 1.0;
    const double x2 = x * x;
    for (int k = 1; k <= 14; k++) {
        term = -term * x2 / ((2 * k - 1) * (2 * k));
        sum += term;
    }
    return sum;
}

constexpr int clog2(int n) {
    int p = 0;
    int v = 1;
    while (v < n) {
        v <<= 1;
        p++;
    }
    return p;
}

template <int SPAN>
struct RrcCoeffTable {
    double val[SPAN + 1];
};

// Coefficienti RRC compile-time (SPS = 2, energia unitaria come MATLAB rcosdesign(alpha, SPAN, 2, 'sqrt'))
// Genera la prima meta' simmetrica h[0 .. SPAN] (h[SPAN] e' il tap centrale di un filtro a 2*SPAN+1 tap).
template <int SPAN>
constexpr RrcCoeffTable<SPAN> make_rrc_coeffs(double alpha) {
    RrcCoeffTable<SPAN> tbl = {{0.0}};
    double energy = 0.0;

    for (int k = 0; k <= SPAN; k++) {
        const double t = (double(k) - double(SPAN)) * 0.5; // SPS = 2
        double val = 0.0;
        if (c_abs(t) < 1e-12) {
            val = 1.0 - alpha + (4.0 * alpha / PI);
        } else if (c_abs(c_abs(4.0 * alpha * t) - 1.0) < 1e-12) {
            const double arg = PI / (4.0 * alpha);
            val = (alpha / c_sqrt(2.0)) * (
                (1.0 + 2.0 / PI) * c_sin(arg) +
                (1.0 - 2.0 / PI) * c_cos(arg)
            );
        } else {
            const double num = c_sin(PI * t * (1.0 - alpha)) +
                               4.0 * alpha * t * c_cos(PI * t * (1.0 + alpha));
            const double den = PI * t * (1.0 - (4.0 * alpha * t) * (4.0 * alpha * t));
            val = num / den;
        }
        tbl.val[k] = val;
        energy += (k == SPAN) ? (val * val) : (2.0 * val * val);
    }

    const double inv_norm = 1.0 / c_sqrt(energy);
    for (int k = 0; k <= SPAN; k++) {
        tbl.val[k] *= inv_norm;
    }
    return tbl;
}

// ============================================================================
// Filtro FIR Sistolico Simmetrico (Architettura AMD DSP48 / DSP58):
//   - Duplicate Tap Delay z^{-N_TAPS} (SRL16) in ingresso al registro D (z^{-1})
//   - Linea di ritardo in cascata z^{-2} (A1+A2) tra DSP adiacenti
//   - Pre-adder (A2 + D) -> Moltiplicatore (* h_i) -> Post-adder (+ PCIN) -> P (z^{-1})
//   - Supporta sia N_TAPS pari (tutti i DSP con pre-adder, es. E1 = 6 tap -> 3 DSP)
//     sia N_TAPS dispari (ultimo DSP sul tap centrale senza pre-adder, es. E0 = 7 tap -> 4 DSP).
//   - Supporta ingresso PCIN sul primo DSP per concatenare E1 -> E0 senza sommatori in fabric.
// ============================================================================
template <int N_TAPS, typename DataT, typename SumT, typename CoeffT, typename MulT, typename AccT>
class SymmetricSystolicFIR {
public:
    static constexpr int  N_DSP    = (N_TAPS + 1) / 2;
    static constexpr bool IS_ODD   = (N_TAPS % 2) != 0;
    static constexpr int  LATENCY  = N_DSP + 2; // latenza in cicli del modello C++

    SymmetricSystolicFIR() {
    #pragma HLS ARRAY_PARTITION variable=pe     complete dim=1
    #pragma HLS ARRAY_PARTITION variable=dup_sr complete dim=1
    #pragma HLS ARRAY_PARTITION variable=coeffs complete dim=1
        reset();
        for (int i = 0; i < N_DSP; i++) {
        #pragma HLS UNROLL
            coeffs[i] = 0;
        }
    }

    void set_coeffs(const CoeffT c[N_DSP]) {
    #pragma HLS INLINE
        for (int i = 0; i < N_DSP; i++) {
        #pragma HLS UNROLL
            coeffs[i] = c[i];
        }
    }

    void reset() {
    #pragma HLS INLINE
        for (int i = 0; i < N_DSP; i++) {
        #pragma HLS UNROLL
            pe[i].a0    = 0;
            pe[i].a1    = 0;
            pe[i].d_reg = 0;
            pe[i].y_reg = 0;
        }
        for (int k = 0; k < N_TAPS; k++) {
        #pragma HLS UNROLL
            dup_sr[k] = 0;
        }
    }

    // Esegue 1 passo della catena sistolica (II = 1):
    //   x_in  : campione in ingresso al primo DSP e al Duplicate Tap Delay
    //   pc_in : ingresso accumulatore in cascata PCIN sul primo DSP (default 0)
    AccT step(DataT x_in, AccT pc_in = 0) {
    #pragma HLS INLINE
    #pragma HLS ARRAY_PARTITION variable=pe     complete dim=1
    #pragma HLS ARRAY_PARTITION variable=dup_sr complete dim=1
    #pragma HLS ARRAY_PARTITION variable=coeffs complete dim=1

        // Uscita registrata dall'ultimo DSP (dopo il registro P finale z^{-1})
        AccT y_out = pe[N_DSP - 1].y_reg;

        // Uscita del Duplicate Tap Delay z^{-N_TAPS} (SRL16)
        DataT x_dup = dup_sr[N_TAPS - 1];

        // Aggiornamento sistolico all'indietro (cosi' ogni DSP legge lo stato del ciclo precedente di DSP[i-1])
        Systolic_Chain:
        for (int i = N_DSP - 1; i >= 0; i--) {
        #pragma HLS UNROLL
            AccT  p_in = (i == 0) ? pc_in : pe[i - 1].y_reg;
            DataT a_in = (i == 0) ? x_in  : pe[i - 1].a1;

            AccT p_next;
            if (IS_ODD && (i == N_DSP - 1)) {
                // Tap centrale (solo per N_TAPS dispari): ingresso D = 0
                MulT prod = SumT(pe[i].a1) * coeffs[i];
                p_next = p_in + AccT(prod);
            } else {
                // Stadio simmetrico completo: (A2 + D) * h_i + PCIN -> 1 DSP48/DSP58 (ama_addmuladd)
                SumT pre  = SumT(pe[i].a1) + SumT(pe[i].d_reg);
                MulT prod = pre * coeffs[i];
                p_next = p_in + AccT(prod);
            }
            pe[i].y_reg = p_next;

            // Avanzamento registri dati: A1 -> A2 (z^{-2}) e SRL16 -> D (z^{-1})
            pe[i].a1    = pe[i].a0;
            pe[i].a0    = a_in;
            pe[i].d_reg = x_dup;
        }

        // Avanzamento Duplicate Tap Delay z^{-N_TAPS}
        Dup_Tap_Delay:
        for (int k = N_TAPS - 1; k > 0; k--) {
        #pragma HLS UNROLL
            dup_sr[k] = dup_sr[k - 1];
        }
        dup_sr[0] = x_in;

        return y_out;
    }

private:
    struct pe_t {
        DataT a0;    // primo registro della cascata z^{-2} (A1)
        DataT a1;    // secondo registro della cascata z^{-2} (A2 -> ACOUT)
        DataT d_reg; // registro D (z^{-1}) alimentato dal Duplicate Tap Delay
        AccT  y_reg; // registro P (z^{-1}) -> PCOUT
    };

    pe_t   pe[N_DSP];
    DataT  dup_sr[N_TAPS];
    CoeffT coeffs[N_DSP];
};

// Linea di ritardo fissa di D cicli (usata per allineare x_e / x_o prima di E0 nella cascata E1 -> E0)
template <int D, typename T>
class DelayLine {
public:
    DelayLine() {
    #pragma HLS ARRAY_PARTITION variable=sr complete dim=1
        reset();
    }

    void reset() {
    #pragma HLS INLINE
        for (int i = 0; i < D; i++) {
        #pragma HLS UNROLL
            sr[i] = 0;
        }
    }

    T step(T in) {
    #pragma HLS INLINE
    #pragma HLS ARRAY_PARTITION variable=sr complete dim=1
        T out = sr[D - 1];
        for (int i = D - 1; i > 0; i--) {
        #pragma HLS UNROLL
            sr[i] = sr[i - 1];
        }
        sr[0] = in;
        return out;
    }

private:
    T sr[D];
};

template <typename T>
class DelayLine<0, T> {
public:
    void reset() {
    #pragma HLS INLINE
    }
    T step(T in) {
    #pragma HLS INLINE
        return in;
    }
};

} // namespace rrc_systolic_detail

// ============================================================================
// Filtro RRC Polifase Parallelo 2->2 (SSR = 2, SPS = 2) Sistolico Simmetrico
//   Parametri di default: SPAN = 6 simboli (13 tap), ALPHA = 0.35
//   Decomposizione polifase H(z) = E0(z^2) + z^{-1} E1(z^2):
//     - E0: (SPAN + 1) = 7 tap simmetrici (dispari) -> 4 DSP
//     - E1: SPAN       = 6 tap simmetrici (pari)    -> 3 DSP
//   Equazioni 2-parallele (2 campioni/clock, II = 1):
//     - Y_e(z) = E0(z) X_e(z) + z^{-1} E1(z) X_o(z)  (catena E1 -> E0: 7 DSP)
//     - Y_o(z) = E0(z) X_o(z) +        E1(z) X_e(z)  (catena E1 -> E0: 7 DSP)
//   Totale: 14 DSP in 2 catene sistoliche pure (0 sommatori in fabric).
// ============================================================================
template <int SPAN = 6, int ALPHA_X100 = 35>
class RRC_polyphase {
    static_assert(SPAN >= 2, "SPAN deve essere >= 2");
    static_assert(ALPHA_X100 > 0 && ALPHA_X100 <= 100, "ALPHA_X100 deve essere in (0, 100]");

public:
    typedef rrc_systolic_detail::data_t data_t;
    typedef rrc_systolic_detail::sum_t  sum_t;
    typedef rrc_systolic_detail::tap_t  tap_t;
    typedef rrc_systolic_detail::mul_t  mul_t;
    typedef rrc_systolic_detail::out_t  out_t;

    static constexpr int    N_TAPS   = 2 * SPAN + 1;
    static constexpr int    N0_TAPS  = SPAN + 1;           // E0: 7 tap per SPAN=6
    static constexpr int    N1_TAPS  = SPAN;               // E1: 6 tap per SPAN=6
    static constexpr int    P0_DSP   = (N0_TAPS + 1) / 2;  // 4 DSP per SPAN=6
    static constexpr int    P1_DSP   = (N1_TAPS + 1) / 2;  // 3 DSP per SPAN=6
    static constexpr int    GUARD    = rrc_systolic_detail::clog2(SPAN + 1);
    static constexpr double ALPHA    = double(ALPHA_X100) / 100.0;

    // Latenza complessiva allineata su entrambi i flussi y_e e y_o (9 cicli per SPAN=6)
    static constexpr int    TOTAL_LATENCY = P0_DSP + P1_DSP + 2;

    typedef ap_fixed<31 + GUARD, 7 + GUARD> acc_t;

    typedef rrc_systolic_detail::SymmetricSystolicFIR<N0_TAPS, data_t, sum_t, tap_t, mul_t, acc_t> FirE0;
    typedef rrc_systolic_detail::SymmetricSystolicFIR<N1_TAPS, data_t, sum_t, tap_t, mul_t, acc_t> FirE1;

    RRC_polyphase() {
        constexpr rrc_systolic_detail::RrcCoeffTable<SPAN> coeffs_d =
            rrc_systolic_detail::make_rrc_coeffs<SPAN>(ALPHA);

        tap_t c_e0[P0_DSP];
        tap_t c_e1[P1_DSP];
    #pragma HLS ARRAY_PARTITION variable=c_e0 complete dim=1
    #pragma HLS ARRAY_PARTITION variable=c_e1 complete dim=1

        // E0: tap pari h[0], h[2], h[4], h[6]
        for (int i = 0; i < P0_DSP; i++) {
        #pragma HLS UNROLL
            c_e0[i] = tap_t(coeffs_d.val[2 * i]);
        }
        // E1: tap dispari h[1], h[3], h[5]
        for (int i = 0; i < P1_DSP; i++) {
        #pragma HLS UNROLL
            c_e1[i] = tap_t(coeffs_d.val[2 * i + 1]);
        }

        fir_e0_ye.set_coeffs(c_e0);
        fir_e0_yo.set_coeffs(c_e0);
        fir_e1_ye.set_coeffs(c_e1);
        fir_e1_yo.set_coeffs(c_e1);

        reset();
    }

    void reset() {
    #pragma HLS INLINE
        fir_e0_ye.reset();
        fir_e0_yo.reset();
        fir_e1_ye.reset();
        fir_e1_yo.reset();
        delay_xe_to_e0.reset();
        delay_xo_to_e0.reset();
        delay_ye_align.reset();
    }

    // Elaborazione parallela 2 campioni/clock (II = 1):
    //   x_e = x[2k],   x_o = x[2k+1]
    //   y_e = y[2(k - TOTAL_LATENCY)], y_o = y[2(k - TOTAL_LATENCY) + 1]
    void run(data_t x_e, data_t x_o, out_t &y_e, out_t &y_o) {
    #pragma HLS INLINE

        // --- Flusso pari y_e: Y_e(z) = E0(z) X_e(z) + z^{-1} E1(z) X_o(z) ---
        // Catena continua 7 DSP: E1(x_o) [3 DSP] -> PCIN -> E0(z^{-(P1-1)} x_e) [4 DSP] -> z^{-1}
        acc_t pc_ye    = fir_e1_ye.step(x_o, acc_t(0));
        data_t xe_d    = delay_xe_to_e0.step(x_e);
        acc_t acc_ye_r = fir_e0_ye.step(xe_d, pc_ye);
        acc_t acc_ye   = delay_ye_align.step(acc_ye_r);

        // --- Flusso dispari y_o: Y_o(z) = E0(z) X_o(z) + E1(z) X_e(z) ---
        // Catena continua 7 DSP: E1(x_e) [3 DSP] -> PCIN -> E0(z^{-P1} x_o) [4 DSP]
        acc_t pc_yo    = fir_e1_yo.step(x_e, acc_t(0));
        data_t xo_d    = delay_xo_to_e0.step(x_o);
        acc_t acc_yo   = fir_e0_yo.step(xo_d, pc_yo);

        // Rounding + saturazione in uscita
        y_e = out_t(acc_ye);
        y_o = out_t(acc_yo);
    }

private:
    FirE0 fir_e0_ye;
    FirE0 fir_e0_yo;
    FirE1 fir_e1_ye;
    FirE1 fir_e1_yo;

    // Ritardi di allineamento ingressi per concatenazione diretta E1 -> E0 via PCIN
    rrc_systolic_detail::DelayLine<P1_DSP - 1, data_t> delay_xe_to_e0; // z^{-2} per SPAN=6
    rrc_systolic_detail::DelayLine<P1_DSP,     data_t> delay_xo_to_e0; // z^{-3} per SPAN=6
    rrc_systolic_detail::DelayLine<1,          acc_t>  delay_ye_align; // z^{-1} per allineare y_e con y_o
};

// Funzione top-level per sintesi Vitis HLS (2 campioni/clock, II = 1)
void rrc_polyphase_systolic_top(
    rrc_systolic_detail::data_t x_e,
    rrc_systolic_detail::data_t x_o,
    rrc_systolic_detail::out_t &y_e,
    rrc_systolic_detail::out_t &y_o
) {
#pragma HLS PIPELINE II=1
    static RRC_polyphase<6, 35> filtro;
    filtro.run(x_e, x_o, y_e, y_o);
}
