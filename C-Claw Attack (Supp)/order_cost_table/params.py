"""Attack parameters for the bottom block of Table tab:order.
B = floor(exp(sqrt(ln(p/2))/3)) with the natural logarithm, X = sqrt(B) * (p/2)^(1/6).
Prints lines "bits B X" for ordercost.
usage: python3 params.py [bits ...]     (default: 128 192 251 256)
p = 2^325 takes about 10 minutes and p = 2^382 about 7 hours on one core."""
import math, sys
for bits in [int(a) for a in sys.argv[1:]] or [128, 192, 251, 256]:
    p = 2.0 ** bits
    B = int(math.exp(math.sqrt(math.log(p / 2)) / 3))
    X = math.sqrt(B) * (p / 2) ** (1 / 6)
    print(bits, B, "%.6g" % X)
