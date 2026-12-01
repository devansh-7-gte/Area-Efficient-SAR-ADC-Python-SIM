// sar_lms.v - LMS weight learning in hardware (foreground, known input).
//
// Per valid sample:
//   y     = sum_i raw_bit_i * W_i + W_off
//   e     = (target <<< EXTRA) - y
//   W_i  += e >>> MU_SHIFT   for every bit that is 1
//   W_off+= e >>> MU_SHIFT
//
// mu = 2^-MU_SHIFT, so the update is a shift and a gated add: no multipliers.
// 'target' is the known input in units of LSB / 2^FRAC (from a reference DAC
// or a stored ramp during the calibration phase). Weights are kept with
// FRAC + EXTRA fractional bits so small updates are not lost to rounding.
// Bit-exact reference: lms_fixed() in python/sar_model.py.
//
// This is FOREGROUND calibration: it needs the true input. Running without a
// known input (true background calibration) needs an extra trick such as a
// split-ADC or a dithered/redundant decision - a stretch goal.

module sar_lms #(
    parameter NB       = 12,
    parameter WW       = 32,
    parameter TW       = 16,   // target width
    parameter EXTRA    = 8,
    parameter MU_SHIFT = 6
) (
    input  wire                 clk,
    input  wire                 rst_n,
    input  wire                 en,          // one update per cycle when high
    input  wire [NB-1:0]        raw,         // raw[NB-1] = first (MSB) decision
    input  wire signed [TW-1:0] target,
    input  wire [3:0]           rd_sel,      // weight read-back: 0..NB-1, NB = offset
    output wire signed [WW-1:0] rd_w,
    output wire signed [WW-1:0] err          // current error, for monitoring
);
    reg signed [WW-1:0] W [0:NB];
    integer i;

    reg signed [WW-1:0] y;
    always @* begin
        y = W[NB];
        for (i = 0; i < NB; i = i + 1)
            if (raw[NB-1-i]) y = y + W[i];
    end

    wire signed [WW-1:0] t_ext = target;
    assign err = (t_ext <<< EXTRA) - y;
    wire signed [WW-1:0] step = err >>> MU_SHIFT;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            for (i = 0; i <= NB; i = i + 1) W[i] <= 0;
        end else if (en) begin
            for (i = 0; i < NB; i = i + 1)
                if (raw[NB-1-i]) W[i] <= W[i] + step;
            W[NB] <= W[NB] + step;
        end
    end

    assign rd_w = W[rd_sel];
endmodule
