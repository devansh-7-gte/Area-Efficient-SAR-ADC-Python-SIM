// sar_cal.v - digital correction datapath for the 12-cycle SAR ADC.
//
//   dout = ( sum_i raw_bit_i * w_i  +  w_off ) >>> (FRAC - OUT_FRAC), clipped
//
// The raw bits are 0 or 1, so "raw_bit * w" is just a gated add: the whole
// datapath is an adder tree, with NO multipliers and NO DSP slices.
//
// Weights come from the least-squares fit (python/sar_model.py), stored in
// LSB units with FRAC fractional bits, two's complement, one per line in
// weights.mem: MSB-cycle weight first, offset term last.
//
// Output word: 10 integer bits + OUT_FRAC fractional bits (10 bits default;
// set OUT_FRAC = 2 for the 11-cycle compact design).

module sar_cal #(
    parameter NB       = 12,            // conversion cycles (raw bits)
    parameter WW       = 16,            // stored weight width
    parameter FRAC     = 4,             // fractional bits in stored weights
    parameter OUT_FRAC = 0,             // fractional bits kept at the output
    parameter OUTW     = 10 + OUT_FRAC, // output width
    parameter WFILE    = "weights.mem"
) (
    input  wire            clk,
    input  wire            rst_n,
    input  wire            valid_in,
    input  wire [NB-1:0]   raw,          // raw[NB-1] = first (MSB) decision
    output reg             valid_out,
    output reg  [OUTW-1:0] dout
);
    localparam AW = WW + 4;              // headroom for the sum of NB+1 terms

    reg signed [WW-1:0] w [0:NB];        // w[0] pairs with raw[NB-1]; w[NB] = offset
    initial $readmemh(WFILE, w);

    reg signed [AW-1:0] acc;
    integer i;
    always @* begin
        acc = w[NB];
        for (i = 0; i < NB; i = i + 1)
            if (raw[NB-1-i]) acc = acc + w[i];
    end

    wire signed [AW-1:0] shifted = acc >>> (FRAC - OUT_FRAC);
    localparam signed [AW-1:0] MAXV = (1 << OUTW) - 1;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            valid_out <= 1'b0;
            dout      <= {OUTW{1'b0}};
        end else begin
            valid_out <= valid_in;
            if (shifted < 0)          dout <= {OUTW{1'b0}};
            else if (shifted > MAXV)  dout <= {OUTW{1'b1}};
            else                      dout <= shifted[OUTW-1:0];
        end
    end
endmodule
