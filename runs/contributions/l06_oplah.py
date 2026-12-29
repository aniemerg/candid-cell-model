"""Return the glutamyl portion of reduced glutathione to shared glutamate.

Start with cytosolic GSH plus free cysteine and glycine. Vary OPLAH and
follow l06_cth.second.ligate and ATP demand. Count glutamyl equivalents
in GSH, oxoproline, free glutamate, vesicle cargo and gamma-glutamylcysteine.
Cys-Gly retains the original cysteine and glycine, awaiting separate salvage.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l06_cth import gsh
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlutamylReturn(Component):
    source = (
        "PMC7022552 human ChaC2, cytosolic GSH cleavage. O14841 rows "
        "26191-93 (IEA, ISS), RHEA:10348. Borrow tight ATP coupling from "
        "rat kidney enzyme isotope experiments PMID 6115861. Ignore reverse "
        "flux at low product, buffer water and protons. Synthetic unsaturated "
        "laws with slower cleavage than ring opening at unit ATP."
    )
    cyclase: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    dipeptide: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(reduced, capacity=ceiling * reduced, grant=proportional)
    cleavage = parameter(0.5 / (U * T), nonnegative=True)
    recovery = parameter(2 / (U * U * T), nonnegative=True)
    split = cycle(
        rate=cleavage * cyclase * reduced,
        per_cycle=[move(1, reduced, cyclic), form(1, dipeptide)], publish_extent=True,
    )
    open_ring = cycle(
        rate=recovery * hydrolase * cyclic * atp,
        per_cycle=[move(1, cyclic, product), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


chac2 = cell.stock(cytosol, "active_chac2", U)
oplah = cell.stock(cytosol, "active_oplah", U)
cyclic = cell.stock(cytosol, "oxoproline", U)
dipeptide = cell.stock(cytosol, "cysteinylglycine", U)
salvage = GlutamylReturn(cyclase=chac2, hydrolase=oplah, reduced=gsh, cyclic=cyclic,
                         dipeptide=dipeptide, product=glutamate, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (salvage, *(
    process for protein in (chac2, oplah) for process in (
        synthesis(protein, 0.05 * U / T, source="Illustrative steady supply at 0.5 U."),
        degradation(protein, 0.1 / T, source="Use the assumed 10 T lifetime of nearby ligases."),
    )
))
start: dict[Stock, Quantity] = {chac2: 0.5 * U, oplah: 0.5 * U, cyclic: 0 * U, dipeptide: 0 * U}
