"""PMID 19509060 reports CDK1 T550 priming before PLK1 binding
and four subsequent modifications promoting gamma-tubulin interaction.
Select one accessible chain on the shared tetramer during mitosis.
Pool T382, S397, S637 and S426 transfer into one completed encounter,
without assuming individual necessity. No reversal over this pulse.

At fixed NEDD1 compare ring recruitment and IFT74 supply with variable
PLK1. Count four chains in each state, PLK1 only in docked, fourteen
gamma in recruited. Primed and docked hold one phosphate, final free
and ring-bound hold five. Other chains remain unmodified.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_fscn1 import FascinMark
from runs.contributions.l01_gravin import free, atp_c, adp_c
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_nedd1 import NeddRecruitment, tetramer, gamma, soluble, polymer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PrimeNedd(FascinMark):
    source = "Assume one CDK1 encounter at 1/(U² T) as for RanBP2 priming."


class PoloDock(BAF45Binding):
    source = "One PLK1 per exposed T550 phosphate, 1/(U T) association and 2 T residence."


class PoloCompletion(Component):
    source = (
        "Approximate four serial 1 T transfers at unit ATP by "
        "one completion hazard of 0.25/T. No intermediate release."
    )
    bound: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    rate = parameter(0.25 / (U * T), nonnegative=True)
    finish = cycle(rate=rate * bound * atp, publish_extent=True,
                   per_cycle=[move(1, bound, complete), form(1, kinase), move(4, atp, adp)])


class PrimedRecruitment(NeddRecruitment):
    source = (
        "Assume twofold basal capture at unchanged 2 T residence, "
        "14 gamma per tetramer, unchanged growth per loaded ring."
    )


primed, docked, final, recruited = states = tuple(cell.stock(cytosol, name, U) for name in (
    "nedd1_tetramer_pt550", "nedd1_tetramer_pt550_plk1",
    "nedd1_tetramer_five_marks", "nedd1_five_marks_gamma_turc",
))
parts: tuple[Component, ...] = (
    PrimeNedd(kinase=pair, free=tetramer, marked=primed, atp=atp_c, adp=adp_c),
    PoloDock(scaffold=primed, partner=free, assembled=docked),
    Access(pool=docked).named("nedd1_plk1_access"),
    PoloCompletion(bound=docked, kinase=free, complete=final, atp=atp_c, adp=adp_c),
    PrimedRecruitment(enzyme=final, gamma=gamma, occupied=recruited,
                      dimers=soluble, lattice=polymer, association=2 / (U * T), gain=1),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
