"""At matched CD-MPR cargo and Rab31 vary GGA1. Compare uncovered
hydrolase arrival and clathrin access by AP-1. Count one GGA1 and
ARF1-GTP in each intermediate, one loaded CD-MPR and clathrin only
in coated. Productive passage returns two GDP forms and two Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_arf1 import active as arf, inactive as resting
from runs.contributions.l11_rin3 import loaded, active, inactive, arrived, monoester, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GgaExport(Component):
    source = (
        "Q9UJY5 PMIDs 12668765 and 15044437 ARF binding and CD-MPR "
        "sorting by GGA1. Select one ARF1, GGA1 and clathrin unit "
        "per receptor site. Assume rapid handoff to the existing Rab31 "
        "route with assisted selection as a parallel branch. Use "
        "1 T unit encounters and 2 T dwell before disengagement, "
        "borrowing Rab31 sorting and reset on delivery. Assume rapid "
        "ARF GAP action at uncoating and buffered water."
    )
    adaptor: Stock = reads_amount(U)
    arf: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * adaptor * arf,
                 per_cycle=[move(1, adaptor, docked), spend(1, arf)])
    leave = cycle(rate=release * docked,
                  per_cycle=[move(1, docked, adaptor), form(1, arf)])
    sort = cycle(rate=capture * docked * cargo * lattice,
                 per_cycle=[move(1, docked, coated), spend(1, cargo), spend(1, lattice)])
    abort = cycle(rate=release * coated,
                  per_cycle=[move(1, coated, docked), form(1, cargo), form(1, lattice)])
    deliver = cycle(rate=transit * coated * rab,
                    per_cycle=[move(1, coated, receptor), form(1, product), form(1, lattice),
                               form(1, adaptor), form(1, resting), move(1, rab, off), form(2, pi)],
                    publish_extent=True)


free, docked, coated = (
    cell.stock(cytosol, name, U) for name in (
        "free_gga1", "tgn_arf1_gga1", "clathrin_arf1_gga1_cd_mpr_hydrolase",
    )
)
parts: tuple[Component, ...] = (
    GgaExport(adaptor=free, arf=arf, resting=resting, docked=docked, cargo=loaded, lattice=lattice,
              coated=coated, rab=active, off=inactive, receptor=arrived, product=monoester, pi=phosphate_c),
    Access(pool=free).named("gga1_access"),
    Access(pool=docked).named("tgn_gga1_access"),
    Access(pool=coated).named("gga1_carrier_access"),
    synthesis(free, 0 * U / T, source="Optional soluble GGA1 supply."),
    degradation(free, 0.1 / T, source="Assume free lifetime as for RIN3."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, docked, coated)}


# GGA1 (UniProt Q9UJY5, GO:0031267) supplies the cytosol pool read by GgaExport.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "GGA1", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
