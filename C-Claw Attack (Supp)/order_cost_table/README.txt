Cost of the list construction in increasing vs decreasing prime order (Section 2, Table tab:order).

ordercost.c   enumerates every B-smooth d <= X depth-first and adds, for the nu(d) entries of degree d,
              the root-findings each order performs (Proposition 1: increasing -> primes P+(d) <= l <= X/d;
              decreasing -> primes l <= min(P-(d), X/d)). Prints |L|, the total numbers of root-findings,
              and T_up/T_down for R(l) = (l+1)^2 and R(l) = (l+1)^log2(3).
              usage: ./ordercost B X        (build: gcc -O2 -o ordercost ordercost.c -lm)
              The sums are accumulated in floating point: exact for the experiment parameters,
              accurate to the printed digits for the attack parameters.
params.py     attack parameters for p = 2^bits: B = floor(exp(sqrt(ln(p/2))/3)), X = B^(1/2) (p/2)^(1/6)
run_table.sh  reproduces both blocks of the table; ./run_table.sh 325 382 adds the two large rows
              (about 10 minutes and 7 hours on one core of an Apple M4)
To change the cost model, edit the lines that fill Rpre[] and Kpre[] in main().
