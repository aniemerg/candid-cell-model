"""One patch of membrane, described two ways. Change only the selected form of PLN."""

from cellmodel import Cell, T, U, compose, run

from .relations import Balances, PumpLaw, ReturnLaw
from .transfers import Pump, ReturnPath

# ----- as two transfers. C and S are state. P and R accumulate for reports.

patch = Cell("patch", source="One patch of membrane. Every amount is a teaching choice.")
cytoplasm = patch.subject("C", "cytoplasm")
reticulum = patch.subject("S", "sarcoplasmic reticulum")
pln = patch.subject("PLN", "phospholamban")
C = patch.stock(cytoplasm, "calcium", U)
S = patch.stock(reticulum, "calcium", U)
phosphorylated = patch.flag(pln, "phosphorylated")

pump = Pump(cytoplasm=C, reticulum=S, phosphorylated=phosphorylated)
back = ReturnPath(cytoplasm=C, reticulum=S).named("return")

unphosphorylated = run(
    compose(patch, pump, back),
    label="transfers, unphosphorylated PLN",
    until=3 * T,
    start={C: 8 * U, S: 2 * U, phosphorylated: False},
)
edited = unphosphorylated.changing({phosphorylated: True}, label="transfers, phosphorylated PLN")

# ----- as relationships. P and R are state. C and S are recovered from the balances.

problem = Cell("problem", source="The same patch. Four unknowns shared by three contributors.")
P = problem.variable("P", U, start=0)
R = problem.variable("R", U, start=0)
C_ = problem.variable("C", U)
S_ = problem.variable("S", U)

pump_law = PumpLaw(pumped=P)
return_law = ReturnLaw(returned=R, reticulum=S_)
balances = Balances(cytoplasm=C_, reticulum=S_, pumped=P, returned=R)

rate_one = run(
    compose(problem, pump_law, return_law, balances),
    label="relations, v = 1",
    until=3 * T,
)
rate_two = rate_one.with_parameters({pump_law.v: 2 * U / T}, label="relations, v = 2")
