// tb_sar_lms.v - trains sar_lms.v on lms_vectors.txt and checks the final
// weights bit-for-bit against lms_expected.txt (both from sar_model.py).
//   iverilog -g2005 -o tb_lms tb_sar_lms.v sar_lms.v && vvp tb_lms
`timescale 1ns/1ps
module tb_sar_lms;
    reg clk = 0, rst_n = 0, en = 0;
    reg  [11:0] raw;
    reg  signed [15:0] target;
    reg  [3:0]  rd_sel = 0;
    wire signed [31:0] rd_w, err;
    integer fh, fe, n, got, errors, k, t_in;
    reg  [11:0] raw_v;
    reg  signed [63:0] w_exp;

    sar_lms dut (.clk(clk), .rst_n(rst_n), .en(en), .raw(raw), .target(target),
                 .rd_sel(rd_sel), .rd_w(rd_w), .err(err));

    always #5 clk = ~clk;

    initial begin
        n = 0; errors = 0;
        fh = $fopen("lms_vectors.txt", "r");
        fe = $fopen("lms_expected.txt", "r");
        if (fh == 0 || fe == 0) begin $display("missing vector files"); $finish; end
        #12 rst_n = 1;
        while (!$feof(fh)) begin
            got = $fscanf(fh, "%h %d\n", raw_v, t_in);
            if (got == 2) begin
                @(negedge clk); raw = raw_v; target = t_in; en = 1;
                n = n + 1;
            end
        end
        @(negedge clk); en = 0;
        for (k = 0; k <= 12; k = k + 1) begin
            got = $fscanf(fe, "%d\n", w_exp);
            rd_sel = k; #1;
            if (rd_w !== w_exp[31:0]) begin
                errors = errors + 1;
                $display("weight %0d: expected %0d got %0d", k, w_exp, rd_w);
            end
        end
        $display("sar_lms: trained on %0d samples, %0d weight mismatches", n, errors);
        $finish;
    end
endmodule
