"""Reproduce the numerical enclosure in E91 V7 from the paper's formulas."""

import csv
from pathlib import Path

from flint import acb, arb, ctx

ctx.prec = 160
HERE = Path(__file__).resolve().parent
S0_LOWER = "2.82487585805439"
S0_UPPER = "2.82487585805440"
COUPLINGS = ("0", "1/100", "1/50", "1/10", "1/5", "1/2")


def initial_bell_value():
    a = arb(1) / 100
    epsilon = arb(1) / 64
    pi_a = arb.pi() * a

    def weight(z):
        return (-2 / (z * (1 - z))).exp()

    j = acb.integral(lambda z, _: weight(z), epsilon, 1 - epsilon).real
    l = acb.integral(
        lambda z, _: weight(z) * (2 * pi_a * (z - arb("0.5"))).cosh(),
        epsilon,
        1 - epsilon,
    ).real
    tail = 2 * epsilon * weight(epsilon)
    i = (l + arb(0).union(tail * pi_a.cosh())) / (j + arb(0).union(tail))
    g_factor = 2 / (1 + 2 * i * pi_a.cosh() + i**2).sqrt()
    f_factor = 2 / (1 + 2 * i * (3 * pi_a).cosh() + i**2).sqrt()
    return i, g_factor, f_factor, 2 * arb(2).sqrt() * g_factor * f_factor


def enclosure(g):
    remainder = 2 * ((2 * g).cosh() - 1 - 2 * g**2)
    lower = (1 - g**2) * arb(S0_LOWER) - g**2 / 2 - remainder
    upper = (1 - g**2) * arb(S0_UPPER) + g**2 / 2 + remainder
    return remainder, lower, upper


def outward(value, places, *, up):
    scaled = value * 10**places
    rounding = scaled.ceil() if up else scaled.floor()
    integer = rounding.unique_fmpz()
    if integer is None:
        raise ArithmeticError(f"Could not certify rounding of {value}")
    whole, fraction = divmod(int(integer), 10**places)
    return f"{whole}.{fraction:0{places}d}"


def main():
    i, g_factor, f_factor, s0 = initial_bell_value()
    if not arb(S0_LOWER) < s0 < arb(S0_UPPER):
        raise ArithmeticError(f"Published S0 enclosure did not verify: {s0}")
    for name, value in (("I", i), ("G", g_factor), ("F", f_factor), ("S0", s0)):
        print(f"{name}: {value}")

    with (HERE / "table.csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(("g", "remainder_upper", "S_lower", "S_upper"))
        for label in COUPLINGS:
            r, lo, hi = enclosure(arb(label))
            writer.writerow(
                (label, outward(r, 9, up=True), outward(lo, 6, up=False), outward(hi, 6, up=True))
            )

    with (HERE / "band_samples.csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(("g", "S_lower", "S_upper"))
        for index in range(501):
            _, lo, hi = enclosure(arb(index) / 1000)
            writer.writerow(
                (f"0.{index:03d}", outward(lo, 12, up=False), outward(hi, 12, up=True))
            )


if __name__ == "__main__":
    main()
