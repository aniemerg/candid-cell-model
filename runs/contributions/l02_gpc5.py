"""P78333. GPC5 carries surface Sonic hedgehog off the producing
membrane when NOTUM cuts its anchor.

Reactome R-HSA-5362427 (lipidated Hh-Np binds GPC5 on the secreting
cell) and R-HSA-5362553 (NOTUM releases Hh-Np with GPC5), within
R-HSA-5362798. PMID 17967162 (Traister 2008): mammalian Notum
releases several glypicans and other GPI-anchored proteins from the
cell surface and stays active outside the cell. PMID 21339334 (Li
2011, rhabdomyosarcoma cell lines, used here for binding only): GPC5
binds Sonic hedgehog and Patched 1 through its glycosaminoglycan
chains and increases Shh binding to Ptc1. No rates in the abstracts.

Redistribution. l11_shh stopped at dual-lipidated SHH on the
producing surface. A supplied surface GPC5 cohort reversibly holds
that SHH. Extracellular NOTUM, the enzyme that also deacylates WNT3A
in l01_notum and is retained as catalyst, cuts the anchor of loaded
or empty GPC5. The loaded ectodomain leaves as a soluble carrier,
and one anchor remnant stays in the membrane. The carrier then hands
SHH to PTCH1 on the receiving surface, forming the engaged receptor
that l01_smo_entry reads, and the empty ectodomain remains outside.
Compare surface SHH, carried SHH, engaged PTCH1 and SMO entry at
matched SHH delivery as GPC5 and NOTUM vary.

Assumed: equal NOTUM action on loaded and empty GPC5, lipids kept
on carried SHH, and handoff to PTCH1 at the direct recognition
scale. DISP and SCUBE2 release is not represented. Extracellular
pools are indexed under cytosol as in the owners. Supply is zero by
default. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_notum import active as notum
from runs.contributions.l01_smo_entry import complex_shh
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_shh import surface as shh
from runs.contributions.l12_hhip import receptor as ptch1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlypicanCarriage(Component):
    source = (
        "R-HSA-5362427, R-HSA-5362553, PMID 17967162, PMID 21339334. "
        "Assumed scales: 1/(U T) encounters and 2 T surface residence "
        "as for PTCH1 recognition, anchor cleavage at the 1/(U T) NOTUM "
        "hazard of l01_notum, and 1/(U T) handoff to PTCH1. One SHH per "
        "GPC5. NOTUM is read and retained. Water buffered."
    )
    glypican: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    carried: Stock = reads_amount(U)
    shed: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    handoff = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=encounter * glypican * ligand,
                 per_cycle=[move(1, glypican, held), spend(1, ligand)])
    undock = cycle(rate=off * held,
                   per_cycle=[move(1, held, glypican), form(1, ligand)])
    release = cycle(rate=cleavage * enzyme * held,
                    per_cycle=[move(1, held, carried), form(1, remnant)], publish_extent=True)
    strip = cycle(rate=cleavage * enzyme * glypican,
                  per_cycle=[move(1, glypican, shed), form(1, remnant)], publish_extent=True)
    deliver = cycle(rate=handoff * carried * receptor,
                    per_cycle=[move(1, carried, shed), move(1, receptor, engaged)],
                    publish_extent=True)


gpc5, held, carried, shed, remnant = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_gpc5", "surface_gpc5_dual_shh", "released_gpc5_dual_shh", "released_gpc5",
    "surface_gpc5_anchor_remnant",
))
parts: tuple[Component, ...] = (
    synthesis(gpc5, 0 * U / T, source="Optional surface GPC5 cohort. Abundance not supplied."),
    degradation(gpc5, 0.1 / T, source="Borrow the 10 T surface lifetime used for FZD5."),
    degradation(carried, 0.05 / T, source="Assume a 20 T extracellular lifetime. Its SHH leaves with it."),
    *(Access(pool=s).named("l02b_" + label) for s, label in (
        (gpc5, "surface_gpc5_access"), (held, "surface_gpc5_shh_access"),
        (carried, "released_gpc5_shh_access"),
    )),
    GlypicanCarriage(glypican=gpc5, ligand=shh, held=held, enzyme=notum, carried=carried,
                     shed=shed, remnant=remnant, receptor=ptch1,
                     engaged=complex_shh).named("l02b_gpc5_shh_carriage"),
)
# Held and carried each hold one GPC5 and one dual-lipid SHH. One
# remnant per cleaved anchor. Each delivery adds one engaged PTCH1
# holding one SHH and leaves one empty ectodomain.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
