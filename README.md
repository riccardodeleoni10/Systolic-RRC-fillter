# Vitis HLS 2-Parallel Polyphase Systolic RRC Filter 🚀

![Language](https://img.shields.io/badge/Language-C%2B%2B%20%7C%20Vitis%20HLS-blue.svg)
![Target](https://img.shields.io/badge/Target-AMD%20ZCU111%20(RFSoC)-red.svg)
![Architecture](https://img.shields.io/badge/Architecture-2--Parallel%20Symmetric%20Systolic-orange.svg)
![Tool](https://img.shields.io/badge/Tool-Vitis%20HLS%20%7C%20Vivado%202023.1-success.svg)

High-throughput **Root-Raised-Cosine (RRC)** pulse-shaping / matched filter in Vitis HLS C++ combining a **2-parallel (SSR = 2) polyphase decomposition** with the native **AMD/Xilinx Symmetric Systolic FIR** architecture (`DSP48E2` / `DSP58`).

Designed for **span = 6 symbols**, **roll-off factor $\alpha = 0.35$**, and **2 samples/symbol (SPS = 2)** (13 symmetric taps), the filter processes **2 samples per clock cycle (`II = 1`)** using **14 DSP48E2 slices** organized as two continuous 7-DSP systolic chains with **zero fabric FIR adders**, achieving **`1.064 ns`** post-synthesis critical path on the **ZCU111 (`xczu28dr-ffvg1517-2-e`)** (easily exceeding **500 MHz / 1 GSPS**).

---

## Table of Contents
1. [Theoretical Background: Root-Raised-Cosine (RRC) Filtering](#1-theoretical-background-root-raised-cosine-rrc-filtering)
2. [Base Hardware Architecture: AMD Symmetric Systolic FIR](#2-base-hardware-architecture-amd-symmetric-systolic-fir)
3. [2-Parallel Polyphase Systolic Architecture (SSR = 2)](#3-2-parallel-polyphase-systolic-architecture-ssr--2)
4. [Verification & Build Flow](#4-verification--build-flow)
5. [Resources & Performance (AMD ZCU111)](#5-resources--performance-amd-zcu111)
6. [Repository Structure](#6-repository-structure)
7. [Future Improvements](#7-future-improvements)

---

## 1. Theoretical Background: Root-Raised-Cosine (RRC) Filtering

### Pulse Shaping & Nyquist Zero-ISI Criterion
In digital communication transceivers, band-limited pulse shaping is required to prevent Inter-Symbol Interference (ISI) while confining the transmitted spectrum. A **Raised-Cosine (RC)** response satisfies the Nyquist zero-ISI criterion, and splitting it equally between transmitter and receiver as two matched **Root-Raised-Cosine (RRC)** filters maximizes the Signal-to-Noise Ratio (SNR) at the optimal sampling instant:

$$H_{\text{RC}}(f) = H_{\text{RRC}}(f) \cdot H_{\text{RRC}}^{*}(f) = \left|H_{\text{RRC}}(f)\right|^2$$

### Closed-Form RRC Impulse Response
Normalized to symbol period $T_s = 1$, the continuous-time RRC impulse response with roll-off factor $\alpha \in (0, 1]$ is:

$$h(t) = \begin{cases} 1 - \alpha + \dfrac{4\alpha}{\pi}, & t = 0 \\[10pt] \dfrac{\alpha}{\sqrt{2}} \left[ \left(1 + \dfrac{2}{\pi}\right) \sin\!\left(\dfrac{\pi}{4\alpha}\right) + \left(1 - \dfrac{2}{\pi}\right) \cos\!\left(\dfrac{\pi}{4\alpha}\right) \right], & t = \pm \dfrac{1}{4\alpha} \\[10pt] \dfrac{\sin\!\left(\pi t (1 - \alpha)\right) + 4\alpha t \cos\!\left(\pi t (1 + \alpha)\right)}{\pi t \left(1 - (4\alpha t)^2\right)}, & \text{otherwise} \end{cases}$$

### Filter Specifications & Fixed-Point Arithmetic
The discrete-time taps are sampled at $t_k = \frac{k - \text{SPAN}}{\text{SPS}}$ for $k = 0, \dots, N-1$, normalized to **unit energy** ($\sum_{k=0}^{N-1} h[k]^2 = 1$, matching MATLAB `rcosdesign(0.35, 6, 2, 'sqrt')`), and computed completely at **compile-time** (`constexpr`) with zero runtime `<cmath>` overhead.

| Parameter | Value | Description |
| :--- | :---: | :--- |
| **Symbol Span (`SPAN`)** | `6` symbols | Truncation window $[-3T_s, +3T_s]$ |
| **Roll-off Factor ($\alpha$)** | `0.35` | 35% excess bandwidth |
| **Oversampling (`SPS`)** | `2` | 2 samples per symbol |
| **Total Taps ($N$)** | `13` | $N = \text{SPAN} \times \text{SPS} + 1$, linear-phase symmetric ($h[k] = h[12-k]$) |
| **Input / Output Data** | `ap_fixed<14, 5>` | 14-bit signed (`Q5.9`); output with `AP_RND, AP_SAT` |
| **Coefficients** | `ap_fixed<16, 1>` | 16-bit signed (`Q1.15`) |
| **Pre-Adder / Multiplier / Accumulator** | `15b` / `31b` / `34b` | Fits natively inside `DSP48E2` (27-bit pre-adder, 27×18 mul, 48-bit P-reg) |

---

## 2. Base Hardware Architecture: AMD Symmetric Systolic FIR

### Solving the "Routing Wall" with Pre-Adder Symmetry
A direct-form 13-tap FIR requires a large combinational adder tree and high-fanout input broadcast nets, which create long routing delays (**Routing Wall**) and limit $F_{\max}$. Because the RRC impulse response is symmetric ($h[k] = h[N-1-k]$), each symmetric sample pair can be summed **before** multiplication using the dedicated **DSP pre-adder**, halving the required multipliers:

$$y[n] = \sum_{k=0}^{\lfloor N/2 \rfloor - 1} h[k]\,\big(x[n-k] + x[n - (N-1-k)]\big) \;+\; \underbrace{h\!\left[\tfrac{N-1}{2}\right] x\!\left[n - \tfrac{N-1}{2}\right]}_{\text{only if } N \text{ is odd}}$$

### Reference AMD DSP Systolic Microarchitecture
The reusable building block `SymmetricSystolicFIR<N_TAPS>` in `RRC_polyphase.cpp` directly implements the AMD symmetric systolic FIR topology:

![AMD Symmetric Systolic FIR Architecture](images/symmetric_systolic_fir.png)
> *Reference Symmetric Systolic FIR structure for AMD/Xilinx DSP slices (`DSP48E2` / `DSP58`), featuring $z^{-2}$ cascade delays, an external `SRL16` Duplicate Tap Delay ($z^{-N}$), $z^{-1}$ D-register, pre-adder (`ADREG`), multiplier (`MREG`), and post-adder cascade (`PREG` → `PCOUT`/`PCIN`).*

Each Processing Element (`PE[i]`, $i = 0, \dots, P-1$, with $P = \lceil N/2 \rceil$ DSPs) contains:
1. **Double Input Cascade ($z^{-2}$):** `a0 → a1` (`A1REG` + `A2REG`), feeding `x[n - 2 - 2i]` to `PE[i]`'s pre-adder.
2. **Duplicate Tap Delay ($z^{-N}$ SRL16) + D-Register ($z^{-1}$):** shifts `x[n]` by $N$ cycles (`dup_sr[N_TAPS]`), then registers it into `d_reg` (`x[n - N - 1]`) inside each DSP.
3. **Pipelined DSP Core (`ama_addmuladd`):** computes `(a1 + d_reg) * h_i + pc_in` through internal `ADREG`, `MREG`, and `PREG` (`PCOUT → PCIN` cascade).
4. **Even & Odd Length Support:**
   - **Even $N = 2P$** (e.g., $N=6 \rightarrow 3$ DSPs): all $P$ DSPs use the pre-adder with `dup_sr` length $z^{-N}$.
   - **Odd $N = 2P - 1$** (e.g., $N=7 \rightarrow 4$ DSPs): DSPs $0 \dots P-2$ use the pre-adder with `dup_sr` length $z^{-N}$, while the final DSP $P-1$ computes the center tap with D-input tied to `0` (`mac_muladd`).

### Wavefront Timing Verification ($N = 6$, $P = 3$ DSPs)
Tracing an impulse $x[0] = 1$ through `SymmetricSystolicFIR<6>` (taps $[c_0, c_1, c_2, c_2, c_1, c_0]$, `dup_sr` = $z^{-6}$):

| Cycle $n$ | `a1[0]` ($z^{-2}$) | `a1[1]` ($z^{-4}$) | `a1[2]` ($z^{-6}$) | `d_reg[0..2]` ($z^{-7}$) | `y_reg[0]` | `y_reg[1]` | `y_reg[2]` | `y_out` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **2** | `1` | `0` | `0` | `0` | $c_0$ | `0` | `0` | `0` |
| **3** | `0` | `0` | `0` | `0` | `0` | $c_0$ | `0` | `0` |
| **4** | `0` | `1` | `0` | `0` | `0` | $c_1$ | $c_0$ | `0` |
| **5** | `0` | `0` | `0` | `0` | `0` | `0` | $c_1$ | **$c_0$** |
| **6** | `0` | `0` | `1` | `0` | `0` | `0` | $c_2$ | **$c_1$** |
| **7** | `0` | `0` | `0` | `1` | $c_0$ | $c_1$ | $c_2$ | **$c_2$** |
| **8** | `0` | `0` | `0` | `0` | `0` | $c_0$ | $c_1$ | **$c_2$** |
| **9** | `0` | `0` | `0` | `0` | `0` | `0` | $c_0$ | **$c_1$** |
| **10** | `0` | `0` | `0` | `0` | `0` | `0` | `0` | **$c_0$** |

The exact symmetric impulse response $[c_0, c_1, c_2, c_2, c_1, c_0]$ emerges with uniform latency `LATENCY = P + 2` cycles (5 cycles for $N=6$, 6 cycles for $N=7$ in the C++ cycle model).

---

## 3. 2-Parallel Polyphase Systolic Architecture (SSR = 2)

### Polyphase Decomposition Preserving Symmetry
Decomposing the 13-tap RRC transfer function $H(z)$ into its 2 polyphase components $H(z) = E_0(z^2) + z^{-1} E_1(z^2)$ yields a remarkable structural property — **both sub-filters remain individually symmetric**:

- **Even phase $E_0(z)$:** $[h_0, h_2, h_4, h_6, h_4, h_2, h_0]$ → **7 taps (odd, symmetric)** → **4 DSP48E2** (`SymmetricSystolicFIR<7>`)
- **Odd phase $E_1(z)$:** $[h_1, h_3, h_5, h_5, h_3, h_1]$ → **6 taps (even, symmetric)** → **3 DSP48E2** (`SymmetricSystolicFIR<6>`)

Processing two interleaved streams per clock cycle — even samples $x_e[k] = x[2k]$ and odd samples $x_o[k] = x[2k+1]$ — produces two filtered outputs per clock cycle according to the 2-parallel polyphase MIMO equations:

$$\begin{aligned}
Y_e(z) &= E_0(z)\,X_e(z) + z^{-1}\,E_1(z)\,X_o(z) \\
Y_o(z) &= E_0(z)\,X_o(z) + E_1(z)\,X_e(z)
\end{aligned}$$

### Zero-Fabric-Adder `E1 → PCIN → E0` Chaining
Rather than adding the outputs of $E_0$ and $E_1$ in LUT fabric, the output of each 3-DSP $E_1$ chain is fed **directly into the `PCIN` port of the first DSP of the corresponding 4-DSP $E_0$ chain**, forming **two uninterrupted 7-DSP systolic columns** (14 DSPs total, **0 fabric FIR adders**).

Because `PCIN` propagates through the $P_0 = 4$ accumulator stages of $E_0$, the $E_1 \to E_0$ path has latency $(P_1 + 2) + P_0 = 9$ cycles while $E_0$'s native latency is $P_0 + 2 = 6$ cycles. Adding compact input alignment shift registers (`z^{-2}` on $x_e$, `z^{-3}` on $x_o$, and `z^{-1}` on $y_e$) aligns both branches and both output streams to an identical latency of **`TOTAL_LATENCY = 9` clock cycles**:

```mermaid
flowchart LR
    subgraph Even_Stream ["Even Output Stream y_e (7 DSP48E2, 0 fabric adders)"]
        direction LR
        XO1["x_o[k]"] --> E1_YE["E1: 6-tap Systolic<br/>(3 DSP48E2, z^-6)"]
        E1_YE -- "PCOUT -> PCIN" --> E0_YE["E0: 7-tap Systolic<br/>(4 DSP48E2, z^-7)"]
        XE1["x_e[k]"] --> D2["Delay z^-2"] --> E0_YE
        E0_YE --> D1["Align z^-1"] --> RND_E["Round & Sat<br/>Q5.9"] --> YE["y_e[k-9]"]
    end

    subgraph Odd_Stream ["Odd Output Stream y_o (7 DSP48E2, 0 fabric adders)"]
        direction LR
        XE2["x_e[k]"] --> E1_YO["E1: 6-tap Systolic<br/>(3 DSP48E2, z^-6)"]
        E1_YO -- "PCOUT -> PCIN" --> E0_YO["E0: 7-tap Systolic<br/>(4 DSP48E2, z^-7)"]
        XO2["x_o[k]"] --> D3["Delay z^-3"] --> E0_YO
        E0_YO --> RND_O["Round & Sat<br/>Q5.9"] --> YO["y_o[k-9]"]
    end
```

---

## 4. Verification & Build Flow

### Standalone C++ Verification Suite (`tb_rrc_polyphase.cpp`)
The testbench verifies the synthesizable top function `rrc_polyphase_systolic_top` against an independent serial direct-form fixed-point golden model across four tests:
1. **Even-phase impulse response** ($x[0] = 1.0$): checks all 13 quantized RRC taps at exact latency `9` cycles.
2. **Odd-phase impulse response** ($x[1] = 1.0$): verifies exact cross-phase alignment ($y[0] = 0$, $y[1..13] = h[0..12]$).
3. **Cascaded TX RRC + RX RRC Zero-ISI check**: feeds the DUT output back through the filter to verify the Nyquist Raised-Cosine peak ($\approx 1.0$) and near-zero symbol-spaced ISI.
4. **1024 pseudo-random sample pairs**: bit-exact match (`0` errors) across full dynamic range including rounding and saturation boundaries.

### Simulation & Build Flow (`sim.tcl` and `build.tcl`)
Open the **Vitis HLS Command Prompt** (which loads both `vitis_hls` and `vivado` into `PATH` via `settings64.bat`):

```bash
# 1. Run bit-exact C-Simulation (tb_rrc_polyphase.cpp)
vitis_hls -f sim.tcl

# 2. Run C-Synthesis + Vivado IP Catalog export (ZCU111 @ 500 MHz / 2.0 ns)
vitis_hls -f build.tcl
```

Optional environment variables allow running **C/RTL Co-Simulation** or **Vivado Out-of-Context Synthesis / Implementation** directly:

```powershell
# PowerShell: run C-Simulation + C/RTL Verilog Co-Simulation
$env:HLS_RUN_COSIM="1"
vitis_hls -f sim.tcl

# PowerShell: run C-Synthesis + IP Export + Vivado Post-Synthesis STA at 500 MHz
$env:HLS_EXPORT_FLOW="syn"   # options: none | ip | syn | impl
vitis_hls -f build.tcl
```

---

## 5. Resources & Performance (AMD ZCU111)

Measured on **Zynq UltraScale+ RFSoC `xczu28dr-ffvg1517-2-e` (ZCU111)** with **Vitis HLS / Vivado 2023.1** at a **`2.000 ns` (`500 MHz`)** clock constraint (`II = 1`, **2 samples/clock = 1.0 GSPS**):

### Post-Synthesis Results (Vivado 2023.1 OOC)

| Metric | Vitis HLS Estimate (`csynth`) | **Vivado 2023.1 Post-Synthesis** | ZCU111 Utilization |
| :--- | :---: | :---: | :---: |
| **Target Clock Period** | `2.000 ns` (500 MHz) | **`2.000 ns` (500 MHz)** | — |
| **Achieved Critical Path** | `2.000 ns`* | **`1.064 ns` (Slack +0.936 ns)** | **Timing Met** |
| **Initiation Interval (II)** | `1` | **`1`** | **2 samples/clk (1.0 GSPS @ 500 MHz)** |
| **DSP48E2** | `14` | **`14`** | `0.33%` (of 4,272) |
| **LUT** | `288` | **`179`** | `0.04%` (of 425,280) |
| **FF** | `1,895` | **`606`** | `0.07%` (of 850,560) |
| **SRL** | `64` | **`112`** | Duplicate Tap Delay (`SRL16`) |
| **BRAM / URAM** | `0` / `0` | **`0` / `0`** | `0%` |

*\*Note on Vitis HLS pre-synthesis timing: Vitis HLS's static pre-synthesis estimator conservatively charges the DSP48E2 pre-adder and multiplier in the same cycle, even though the generated Verilog macro (`ama_addmuladd`) properly instantiates all internal pipeline registers (`ad_reg`, `m_reg`, `p_reg`). Real Vivado post-synthesis Static Timing Analysis confirms a **`1.064 ns`** critical path (reaching the UltraScale+ `-2` DSP48E2 silicon ceiling of ~741 MHz).*

### DSP Breakdown (14 DSP48E2 Total)
- **2× `am_addmul`**: first stage of each $E_1$ chain (`PCIN = 0`)
- **10× `ama_addmuladd`**: pre-adder + multiplier + post-adder (`PCOUT → PCIN` cascade)
- **2× `mac_muladd`**: final center-tap stage $h_6$ of each $E_0$ chain

---

## 6. Repository Structure

```text
├── RRC_polyphase.cpp            # Parametric 2-parallel polyphase symmetric systolic RRC (HLS)
├── tb_rrc_polyphase.cpp         # Standalone C++ testbench (impulse, zero-ISI, 1024 random bit-exact)
├── sim.tcl                      # Vitis HLS simulation script (csim + optional C/RTL cosim)
├── build.tcl                    # Vitis HLS build script (csynth + Vivado IP export / OOC syn/impl)
├── images/
│   └── symmetric_systolic_fir.png  # AMD DSP symmetric systolic FIR reference diagram
├── .gitignore
└── README.md
```

---

## 7. Future Improvements
1. **AXI4-Stream (`axis`) Interfaces:** Wrap `x_e/x_o` and `y_e/y_o` into packed AXI4-Stream channels (`hls::stream`) for direct plug-and-play connection to the ZCU111 RF Data Converter (RFDC) IP.
2. **Higher Super-Sample Rate (SSR = 4 / 8):** Extend the systolic polyphase array to match multi-GSPS RFSoC DAC/ADC tile widths.
3. **Runtime Coefficient Reload (AXI4-Lite):** Expose `coeffs[]` over AXI4-Lite to dynamically switch roll-off factors ($\alpha = 0.20, 0.25, 0.35$) at runtime without resynthesis.
