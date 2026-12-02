###############################################################################
# Vitis HLS Simulation Script - 2-Parallel Polyphase Systolic RRC Filter
#
# Usage (from Vitis HLS Command Prompt):
#   vitis_hls -f sim.tcl
#
# Optional environment variable overrides:
#   HLS_PART       (default: xczu28dr-ffvg1517-2-e  [AMD ZCU111 RFSoC])
#   HLS_CLK_PERIOD (default: 2.0                    [500 MHz -> 1 GSPS])
#   HLS_RUN_COSIM  (default: 0                      [1 = also run C/RTL cosim])
###############################################################################

proc get_env_or_default {var_name default_val} {
    if {[info exists ::env($var_name)] && $::env($var_name) ne ""} {
        return $::env($var_name)
    }
    return $default_val
}

set PROJ_NAME   "rrc_polyphase_hls"
set SOL_NAME    "solution_zcu111"
set TOP_FUNC    "rrc_polyphase_systolic_top"
set PART        [get_env_or_default "HLS_PART"       "xczu28dr-ffvg1517-2-e"]
set CLK_PERIOD  [get_env_or_default "HLS_CLK_PERIOD" "2.0"]
set RUN_COSIM   [get_env_or_default "HLS_RUN_COSIM"  0]

puts "=================================================================="
puts "  Simulating Polyphase Systolic RRC Filter (Vitis HLS)"
puts "  Top Function : $TOP_FUNC"
puts "  Target Part  : $PART"
puts "  Clock Period : ${CLK_PERIOD} ns"
puts "  C/RTL CoSim  : $RUN_COSIM"
puts "=================================================================="

open_project -reset $PROJ_NAME
set_top $TOP_FUNC

add_files     RRC_polyphase.cpp
add_files -tb tb_rrc_polyphase.cpp

open_solution -reset $SOL_NAME -flow_target vivado
set_part $PART
create_clock -period $CLK_PERIOD -name default

# 1. C Simulation (bit-exact verification against golden model)
puts ">>> Running C Simulation (csim_design)..."
csim_design -clean

# 2. Optional C/RTL Co-Simulation (requires csynth first)
if {$RUN_COSIM} {
    puts ">>> Running C Synthesis for Co-Simulation (csynth_design)..."
    csynth_design
    puts ">>> Running C/RTL Co-Simulation (cosim_design)..."
    cosim_design -rtl verilog
}

close_project
exit
