"""Compare VARP carrier delivery and distal annealing as NEFM supply
varies at fixed NEFL. Use the existing incorporated tetramer as a
segment mass unit. Count two light and two medium chains per mobile,
traveling or delivered unit, four each per annealed pair. Axon and
soma are regions of cytosol. Keep dendritic anchors separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_kif5a import motor, atp_c, adp_c, phosphate_c
from runs.contributions.l12_nefm import packed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AxonalNeurofilament(Component):
    source = (
        "PMID 19812246 kinesin-1A-dependent neurofilament movement in "
        "mouse neurons. Follow first outward leg only, permissive tracks. "
        "Assume one dimer per cargo unit, 1/(U T) loading and one ATP "
        "equivalent per trip as for VARP. Slow effective transit fourfold "
        "to include pauses. PMID 36989035 axonal polymer annealing, "
        "assume 1 T fractional loss at 1 U, stop before severing."
    )
    somatic: Stock = reads_amount(U)
    kinesin: Stock = reads_amount(U)
    traveling: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    step = parameter(0.25 / (U * T), nonnegative=True)
    fusion = parameter(0.5 / (U * T), nonnegative=True)
    recruit = cycle(rate=loading * somatic * kinesin,
                    per_cycle=[move(1, somatic, traveling), spend(1, kinesin)])
    arrive = cycle(rate=step * traveling * atp, publish_extent=True,
                   per_cycle=[move(1, traveling, distal), form(1, kinesin),
                              move(1, atp, adp), form(1, pi)])
    anneal = cycle(rate=fusion * distal * distal, per_cycle=[spend(2, distal), form(1, joined)])


traveling, distal, joined = (cell.stock(cytosol, name, U) for name in (
    "kif5a_nefl_nefm", "axonal_nefl_nefm", "annealed_axonal_nefl_nefm_pairs",
))
parts: tuple[Component, ...] = (
    AxonalNeurofilament(somatic=packed, kinesin=motor, traveling=traveling, distal=distal,
                        joined=joined, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (traveling, distal, joined)}
