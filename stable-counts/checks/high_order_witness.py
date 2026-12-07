"""Outward interval witness for the nonempty p >= 20 region at b=0."""
from all_margins import P, binary_entropy
from interval_normal import _normal_cdf
z = P("1.8")
pressure_lower_trial = (2*_normal_cdf(z)).ln() - z.square()/38
cap_entropy = binary_entropy(P(".25"))
if pressure_lower_trial.lower <= cap_entropy.upper:
    raise ArithmeticError("The one-state trial does not exceed the Hamming cap rate.")
print("p=20 zero-margin total-pressure trial", pressure_lower_trial)
print("H(1/4)", cap_entropy)
