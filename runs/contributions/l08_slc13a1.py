"""Apical sulfate recovery in an illustrative renal epithelial cohort.

Q9BZW2 GO:0015382. PMC1866268 reports human NaS1 sulfate Km ~0.4 mM,
sodium half saturation ~30 mM and coupling of at least three sodium.
Use three, a fixed favorable gradient and a common illustrative 10 mM/U
external scale. Sodium occupancy is a single effective saturation term.
Compare sodium pump demand and cytosolic PAPS formation at matched
surface sulfate pulses with and without SLC13A1.

R-HSA-174389, the APS kinase step of PAPSS1 (O43252). Its own
substrate limits it. PMID 15065880 (recombinant human brain
isoform): APS Km 4.2 micromolar and substrate inhibition Ki 47.9
micromolar at saturating MgATP, best rate near 15 micromolar APS,
MgATP Km 0.14 mM. PMID 17540769: the inhibition is uncompetitive
and acts at micromolar APS. So when sulfate entry and activation
outrun the kinase, APS piles up and PAPS formation falls instead of
rising, and sulfotransferases, Golgi PAPS carriers and BPNT1 see
less donor while PAPSS2 in l10_papss2 shares the same APS. Only
ratios are taken: Ki over Km of 11.4 on the existing 1 U APS
scale, and Km over the 2.5 mM MgATP that paper calls cell-like,
0.056, read against the 1 U standing ATP. At low APS and 1 U ATP
the step keeps its earlier first-order rate. The measured kinase
capacity, about a quarter of the sulfurylase after correcting the
0.12 against 0.77 micromol/min/mg for inhibition, is not applied
because the activation law here is not saturable. The kinetic
change is implemented without execution.

R-HSA-174392, the ATP sulfurylase step. Its own product limits
it. PMID 15065880: APS binds the sulfurylase site with Kiq 18 nM
against MgATP (Kia 1 mM), and overall PAPS synthesis ran at 0.09
to 0.12 micromol/min/mg against 0.77 for the sulfurylase alone and
0.47 when added APS kinase kept APS low. So APS that the kinase
has not yet taken holds activation back, and sulfate entering
faster does not raise PAPS in proportion. Sulfate left unactivated
stays for the exchangers that share it. The half-inhibition scale
is 18 nM raised 3.5-fold by 2.5 mM MgATP, 63 nM, over the 4.2
micromolar kinase Km that sets 1 U APS: 0.015 U. It is held fixed
and does not follow ATP. The same scale is borrowed for PAPSS2 in
l10_papss2 so the two isoforms share one APS rule. Reversal by
PPi is still not modeled. Implemented without execution.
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
        "enzyme and forward activation under low PPi. Buffer Mg and "
        "protons. Choose 1 T per activation step at unit enzyme and "
        "ATP. APS kinase: saturable ATP and uncompetitive APS "
        "substrate inhibition from PMID 15065880 and 17540769, 1/T "
        "capacity per U enzyme assumed. Sulfurylase: APS product "
        "inhibition at 0.015 U from the same paper. Limit entry to 0.1 U/T per "
        "carrier U for a small draw on the 3 U external sodium cohort."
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
    kinase = parameter(1 / T, nonnegative=True)
    k_atp = parameter(0.056 * U, within=(0.001, 1000))
    k_aps = parameter(1 * U, within=(0.001, 1000))
    k_i = parameter(11.4 * U, within=(0.001, 100000))
    k_q = parameter(0.015 * U, within=(0.0001, 1000))
    enter = cycle(
        rate=transport * carrier * outside / (k_s + outside) * na_out / (k_na + na_out),
        per_cycle=[move(1, outside, inside), move(3, na_out, na_in)], publish_extent=True,
    )
    activate = cycle(
        # APS product inhibition of the sulfurylase site. k_q stays positive.
        rate=activation * enzyme * inside * atp / (1 + aps / k_q),
        per_cycle=[move(1, inside, aps), spend(1, atp), form(1, ppi)], publish_extent=True,
    )
    phosphorylate = cycle(
        # k_atp, k_aps and k_i stay positive, so no divisor can reach zero.
        rate=kinase * enzyme * atp / (k_atp + atp) * aps / (k_aps + aps + aps * aps / k_i),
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
