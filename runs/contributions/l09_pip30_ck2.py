"""UPM-Q9GZU8. CK2 phosphorylation lets PIP30 hold PA28gamma on the proteasome.

PMID 29934401 (Jonik-Nowak et al. 2018, human cell lines and purified
proteins, read at PMC6048556): CK2 phosphorylates two SDSE motifs of
PIP30 (PSME3IP1, FAM192A) that include Ser222 and Ser228. Purified
PA28gamma binds phosphorylated PIP30 better than the plain form, the
SS-AA mutant binds less, and only phosphorylated PIP30 comes down with
PA28gamma after CK2 inhibition. Lambda phosphatase reaches free PIP30
but not PIP30 bound to PA28gamma.

l09_psme3ip1 took the phosphates for granted. Its free pool
(available_fam192a) now stands for the phosphorylated form, the main one
in cells. A phosphatase turns that pool into plain PIP30, which cannot
hold a cap, and the nuclear CK2 of l04_phax restores it. The capped and
p21-loaded complexes keep their phosphates, so binding protects the
modified form. Lower CK2 and follow plain PIP30, PIP30-held cores and
p21 disposal. Lost phosphorylation frees cores for the shared nuclear
slots of l09_spop. Count PIP30 as plain, free, core-bound, p21-loaded
and spliceosomal, with two phosphates on all but plain.

l04_pre_star draws FAM192A from the phosphorylated pool. Whether that
step needs the phosphates is unknown, so do not read a splicing change
on CK2 loss as supported. The default cell now keeps about a tenth of
PIP30 plain. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_phax import ck2
from runs.contributions.l04_pre_star import free
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class Pip30Phosphorylation(Component):
    source = (
        "PMID 29934401 for kinase, sites and protection, no rate read. "
        "Borrow the assumed 1/(U U T) CK2 scale of l04_phax and assume "
        "0.1/T removal by excess phosphatase, slow enough to leave most "
        "PIP30 phosphorylated as seen in cells. Two sites move together. "
        "Weak binding by plain PIP30 is left out. Nuclear ATP is buffered "
        "by the shared pool."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.1 / T, nonnegative=True)
    prime = cycle(rate=activity * kinase * plain * atp,
                  per_cycle=[move(1, plain, modified), move(2, atp, adp)], publish_extent=True)
    strip = cycle(rate=removal * modified, per_cycle=[move(1, modified, plain), form(2, pi)])


plain = cell.stock(nucleus, "unphosphorylated_pip30", U)
parts: tuple[Component, ...] = (
    Pip30Phosphorylation(kinase=ck2, plain=plain, modified=free, atp=atp_c, adp=adp_c,
                         pi=phosphate_c).named("l09_pip30_ck2_sites"),
)
start: dict[Stock, Quantity] = {plain: 0 * U}
