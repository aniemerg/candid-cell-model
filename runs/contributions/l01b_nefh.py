"""P12036 NEFH. The limiting subunit is NEFL: the heavy chain cannot
build a filament by itself, so every NEFH position depends on a
backbone made from the light chain this cell already supplies.

Which subunit is limiting. The record's function lead states that
neurofilaments usually contain the three intermediate filament proteins
NEFL, NEFM and NEFH, and GO:0005200, structural constituent of
cytoskeleton, is an IMP from PMID 7536898, assembly work on these
subunits. The established reading of that work is that NEFL is the
obligate subunit: it polymerizes, and NEFM and NEFH require it, which
is why a NEFH arm has to be written against an NEFL-containing backbone
rather than against a pool of its own. That is the step here: a
backbone from soluble NEFL and NEFM, then one heavy chain per backbone
position.

What another component sees. soluble_nefl is the pool l02_sacs reads,
where sacsin holds the light chain and the limiting case leaves a local
scaffold lacking NEFL; its proportional ceiling is declared there.
soluble_nefm is the product of the ELAVL2 and LC1 translation route in
l04_hub_lc1. Backbone assembly draws on both, so sacsin retention and
this assembly now compete for the light chain, and a NEFM pulse through
that translation route reaches filament mass here. Releasing a heavy
chain returns it to its own pool and frees the position, without
returning the backbone to subunits.

Assumptions and limits. One NEFL and one NEFM per backbone unit and one
NEFH per unit are bookkeeping equivalents, not a measured ratio: the
reported subunit ratios in axonal neurofilaments are substoichiometric
for NEFH and vary between preparations, and this cell resolves no
lattice geometry. The heavy chain is written as a reversible occupancy
of a backbone position rather than as co-polymerization, which is what
lets release change what is available; the KSP tail, its
phosphorylation and the crossbridge spacing it sets are not
represented. Backbone disassembly is not represented either, so the
unit is an accumulating sink: unknown, not zero. Implemented here, not
run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l02_sacs import soluble as light
from runs.contributions.l04_hub_lc1 import nefm as medium
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BackboneAssembly(Component):
    source = (
        "PMID 7536898 (IMP for GO:0005200) and the function lead support "
        "NEFL as the obligate subunit with NEFM and NEFH assembling onto "
        "it. Borrowed: the irreversible 1/(U T) assembly at unit partners "
        "this cell uses for stable subunit additions. Assumed: one of each "
        "chain per unit, no nucleation step, and no disassembly over the "
        "pulse. No rate is measured for human neurofilament assembly in "
        "the cited record."
    )
    light: Stock = reads_amount(U)
    medium: Stock = reads_amount(U)
    unit: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=assembly * light * medium,
                 per_cycle=[spend(1, light), spend(1, medium), form(1, unit)],
                 publish_extent=True)


class HeavyChainPosition(TransContact):
    source = (
        "Reuse the cell's reversible 1:1 encounter arithmetic unchanged, "
        "1/(U T) at unit partners and a 2 T mean residence. No affinity is "
        "measured for the heavy chain against an assembled backbone, and "
        "the residence is certainly short beside an axonal neurofilament's "
        "lifetime: it is the cell's standard reversible scale, replaceable "
        "once an assembly or exchange rate is available."
    )


free = cell.stock(cytosol, "free_nefh", U)
unit = cell.stock(cytosol, "neurofilament_nefl_nefm_unit", U)
decorated = cell.stock(cytosol, "neurofilament_nefl_nefm_nefh", U)
parts: tuple[Component, ...] = (
    BackboneAssembly(light=light, medium=medium, unit=unit).named("l01b_nefl_nefm_backbone"),
    HeavyChainPosition(receptor=free, sites=unit,
                       occupied=decorated).named("l01b_nefh_position"),
    # Free NEFH is drawn by both the position and its loss, so it carries a
    # policy. The backbone unit has one draw and needs none.
    Access(pool=free).named("l01b_free_nefh_access"),
    synthesis(free, 0 * U / T,
              source="Optional neuronal NEFH pulse, off by default. No Translation makes it "
                     "yet and the hepatocyte tables give it no copy number or half-life: "
                     "unknown, not zero."),
    degradation(free, 0.05 / T,
                source="Borrow the 20 T free lifetime this cell uses for unassembled "
                       "cytoskeletal subunits. Applied to the free chain only; an assembled "
                       "neurofilament is long lived in an axon and carries no loss here."),
)
# Compare filament units, decorated positions and the NEFL left to
# sacsin across matched NEFL, NEFM and NEFH pulses. Each unit holds one
# light and one medium chain, and each decorated unit one of all three.
start: dict[Stock, Quantity] = {free: 0 * U, unit: 0 * U, decorated: 0 * U}
