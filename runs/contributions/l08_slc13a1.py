"""Apical sulfate recovery in an illustrative renal epithelial cohort.

Q9BZW2 GO:0015382. PMC1866268 reports human NaS1 sulfate Km ~0.4 mM,
sodium half saturation ~30 mM and coupling of at least three sodium.
Use three, a fixed favorable gradient and a common illustrative 10 mM/U
external scale. Sodium occupancy is a single effective saturation term.
Compare sodium pump demand and cytosolic PAPS formation at matched
surface sulfate pulses with and without SLC13A1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l08_sulf1 import sulfate as outside
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l10_sult2b1 import paps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SulfateRecovery(Component):
    source = (
        "Human PAPSS1 chemistry PMC1941671. Assume cytosol-accessible "
        "enzyme and forward activation under low PPi. Ignore substrate "
        "inhibition and buffer Mg and protons. Choose 1 T per activation "
        "step at unit enzyme and ATP. Limit entry to 0.1 U/T per carrier "
        "U for a small draw on the 3 U external sodium cohort."
    )
    carrier: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    aps: Stock = reads_amount(U)
    paps: Stock = reads_amount(U)
    transport = parameter(0.1 / T, nonnegative=True)
    k_na = parameter(3 * U, within=(0.001, 1000))
    k_s = parameter(0.04 * U, within=(0.001, 1000))
    activation = parameter(1 / (U * U * T), nonnegative=True)
    kinase = parameter(1 / (U * U * T), nonnegative=True)
    enter = cycle(
        rate=transport * carrier * outside / (k_s + outside) * na_out / (k_na + na_out),
        per_cycle=[move(1, outside, inside), move(3, na_out, na_in)], publish_extent=True,
    )
    activate = cycle(
        rate=activation * enzyme * inside * atp,
        per_cycle=[move(1, inside, aps), spend(1, atp), form(1, ppi)], publish_extent=True,
    )
    phosphorylate = cycle(
        rate=kinase * enzyme * aps * atp,
        per_cycle=[move(1, aps, paps), move(1, atp, adp)], publish_extent=True,
    )


carrier = cell.stock(cytosol, "apical_slc13a1", U)
enzyme = cell.stock(cytosol, "active_papss1", U)
inside = cell.stock(cytosol, "inorganic_sulfate", U)
aps = cell.stock(cytosol, "adenosine_phosphosulfate", U)
path = SulfateRecovery(carrier=carrier, enzyme=enzyme, outside=outside, inside=inside,
                       na_in=sodium_in, na_out=sodium_out, atp=atp_c, adp=adp_c,
                       ppi=ppi, aps=aps, paps=paps)
parts: tuple[Component, ...] = (
    path,
    *(synthesis(e, 0.05 * U / T, source="Assume balanced delivery at 1 U.")
      for e in (carrier, enzyme)),
    *(degradation(e, 0.05 / T, source="Illustrative 20 T active lifetime.")
      for e in (carrier, enzyme)),
)
# Surface sulfate can also come from SULF1. Entry equals inside + APS +
# phosphorylation extent, with one ATP per activation and phosphorylation.
start: dict[Stock, Quantity] = {carrier: 1 * U, enzyme: 1 * U, inside: 0 * U, aps: 0 * U}
