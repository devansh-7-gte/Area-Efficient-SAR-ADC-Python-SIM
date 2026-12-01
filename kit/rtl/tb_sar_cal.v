// tb_sar_cal.v - bit-exact check of sar_cal.v against python/sar_model.py.
// Needs weights.mem and vectors.txt (written by sar_model.py) in the run dir.
//   iverilog -g2005 -o tb_cal tb_sar_cal.v sar_cal.v && vvp tb_cal
`timescale 1ns/1ps
module tb_sar_cal;
    reg clk = 0, rst_n = 0, valid_in = 0;
    reg  [11:0] raw;
    wire        valid_out;
    wire [9:0]  dout;
    integer fh, n, errors, got, expect_q;
    reg  [11:0] raw_v;

    sar_cal dut (.clk(clk), .rst_n(rst_n), .valid_in(valid_in), .raw(raw),
                 .valid_out(valid_out), .dout(dout));

    always #5 clk = ~clk;

    initial begin
        errors = 0; n = 0;
        fh = $fopen("vectors.txt", "r");
        if (fh == 0) begin $display("cannot open vectors.txt"); $finish; end
        #12 rst_n = 1;
        while (!$feof(fh)) begin
            got = $fscanf(fh, "%h %d\n", raw_v, expect_q);
            if (got == 2) begin
                @(negedge clk); raw = raw_v; valid_in = 1;
                @(posedge clk); #1;
                if (dout !== expect_q[9:0]) begin
                    errors = errors + 1;
                    if (errors < 10)
                        $display("MISMATCH raw=%h expected %0d got %0d", raw_v, expect_q, dout);
                end
                n = n + 1;
            end
        end
        $display("sar_cal: %0d vectors, %0d mismatches", n, errors);
        $finish;
    end
endmodule
