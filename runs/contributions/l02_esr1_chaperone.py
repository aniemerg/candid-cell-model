"""R-HSA-8939204 PMIDs 11162936 and 19274700. Select a mobile
ESR1 cohort before nuclear retention and 17beta-estradiol from
the SULT1E1 pool. Count one p23 and one HSP90AA1 dimer per
competent site. Release both after ligand capture. Two receptor
chains and two steroids per new nuclear dimer. Compare conjugation
and TFF1 induction after replacing preactivated ESR1 with monomers.
No claim that all unliganded ESR1 is cytosolic.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_esr1 import esr1
from runs.contributions.l05_sult1e1 import estradiol
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_fkbp8 import empty
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EstrogenLoading(Component):
    source = (
        "Assume 1 T assembly and ligand capture at unit inputs, "
        "one ATP per productive HSP90 cycle as for CDC37. Assume "
        "2 T hormone escape before release. Pool nuclear entry with "
        "dimerization using a pair symmetry factor. Closed pulse."
    )
    receptor: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    p23: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    load = cycle(rate=assembly * receptor * dimer * p23,
                 per_cycle=[move(1, receptor, ready), spend(1, dimer), spend(1, p23)])
    bind = cycle(rate=capture * ready * ligand,
                 per_cycle=[move(1, ready, engaged), spend(1, ligand)])
    escape = cycle(rate=off * engaged, per_cycle=[move(1, engaged, ready), form(1, ligand)])
    release = cycle(rate=turnover * engaged * atp,
                    per_cycle=[move(1, engaged, released), form(1, dimer), form(1, p23),
                               move(1, atp, adp), form(1, pi)])
    enter = cycle(rate=pairing * released * released,
                  per_cycle=[spend(2, released), form(1, nuclear)], publish_extent=True)


receptor, p23, ready, engaged, released = states = tuple(cell.stock(cytosol, name, U) for name in (
    "unliganded_esr1", "available_ptges3", "esr1_hsp90_p23", "esr1_hsp90_p23_e2", "esr1_e2",
))
parts: tuple[Component, ...] = (
    EstrogenLoading(receptor=receptor, dimer=empty, p23=p23, ready=ready, ligand=estradiol,
                    engaged=engaged, released=released, nuclear=esr1, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=estradiol).named("estradiol_access"),
    Access(pool=engaged).named("esr1_hsp90_access"),
    # Chaperone loading and the loss in l07_tfap2a_esr1 both draw on
    # unliganded receptor. Its one policy sits here with the owner.
    Access(pool=receptor).named("unliganded_esr1_access"),
    # Dimerisation here and the DNAAF4 capture of l02b_dnaaf4_esr1 both
    # spend the liganded monomer. One policy, here with its owner.
    Access(pool=released).named("esr1_e2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
