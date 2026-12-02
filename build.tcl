###############################################################################
# Vitis HLS Build Script - 2-Parallel Polyphase Systolic RRC Filter
#
# Usage (from Vitis HLS Command Prompt):
#   vitis_hls -f build.tcl
#
# Optional environment variable overrides:
#   HLS_PART        (default: xczu28dr-ffvg1517-2-e  [AMD ZCU111 RFSoC])
#   HLS_CLK_PERIOD  (default: 2.0                    [500 MHz -> 1 GSPS])
#   HLS_EXPORT_FLOW (default: ip                     [none | ip | syn | impl])
#     - none : C-Synthesis only (fastest)
#     - ip   : C-Synthesis + Vivado IP Catalog export (.zip)
#     - syn  : C-Synthesis + IP export + Vivado OOC Synthesis & STA timing
#     - impl : C-Synthesis + IP export + Vivado OOC Place & Route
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
set PART        [get_env_or_default "HLS_PART"        "xczu28dr-ffvg1517-2-e"]
set CLK_PERIOD  [get_env_or_default "HLS_CLK_PERIOD"  "2.0"]
set EXPORT_FLOW [get_env_or_default "HLS_EXPORT_FLOW" "ip"]

puts "=================================================================="
puts "  Building Polyphase Systolic RRC Filter (Vitis HLS)"
puts "  Top Function : $TOP_FUNC"
puts "  Target Part  : $PART"
puts "  Clock Period : ${CLK_PERIOD} ns"
puts "  Export Flow  : $EXPORT_FLOW"
puts "=================================================================="

open_project -reset $PROJ_NAME
set_top $TOP_FUNC

add_files     RRC_polyphase.cpp
add_files -tb tb_rrc_polyphase.cpp

open_solution -reset $SOL_NAME -flow_target vivado
set_part $PART
create_clock -period $CLK_PERIOD -name default

# 1. C Synthesis (HLS -> Verilog/VHDL RTL)
puts ">>> Running C Synthesis (csynth_design)..."
csynth_design

# 2. Optional RTL IP Export & Vivado Synthesis / Implementation
if {$EXPORT_FLOW eq "ip"} {
    puts ">>> Exporting Vivado IP Catalog package..."
    export_design -format ip_catalog -rtl verilog
} elseif {$EXPORT_FLOW eq "syn" || $EXPORT_FLOW eq "impl"} {
    puts ">>> Exporting Vivado IP & running Vivado OOC flow=$EXPORT_FLOW..."
    export_design -format ip_catalog -rtl verilog -flow $EXPORT_FLOW
}

close_project
exit
