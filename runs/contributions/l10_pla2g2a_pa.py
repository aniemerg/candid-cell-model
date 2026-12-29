"""R-HSA-1602446. Secreted group IIA PLA2 opens exposed PA at sn-2.

At fixed exposed 16:0/18:1 PA compare the LIPH and LIPI route to
2-oleoyl LPA and LPAR6 with this sn-2 route, with and without outer
sphingomyelin. One PA gives one 1-palmitoyl LPA and one outside oleate,
which FATP4 can trap. LIPH and LIPI release palmitate from the same PA
instead. PLPP2 can remove the phosphate, leaving monopalmitoylglycerol.
The glycerol backbone is counted once across PA, LPA and monoglyceride.

The event lists many secreted members. Select PLA2G2A P14555, the one
with measured PA preference, in place of the queued PLA2G12A Q9BZM1,
whose activity on vesicles is very low (PMID 12359733, 11031251).
Conditional on a secreted cohort and exposed PA. Both start empty.
Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_liph import pa
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l08_fatp4 import outside as oleate
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_plpp2 import enzyme as plpp2
from runs.contributions.l12_smpd3 import outside as sphingomyelin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SecretedSn2Cleavage(Component):
    source = (
        "Reactome R-HSA-1602446. Snitko et "
        "al. 1997 Biochem J 321:737 (PMID 9032461), recombinant human "
        "class II enzyme on polymerized mixed liposomes: PA strongly "
        "preferred over PE, PS and PC. Fourcade et al. 1995 Cell 80:919 "
        "(PMID 7697722): the enzyme acts on shed microvesicles with lost "
        "asymmetry, makes LPA, and is stimulated when sphingomyelin is "
        "degraded. Neither gives a per-enzyme rate usable here. "
        "Borrowed: l06_liph 1/T turnover and 1 U midpoint for the same "
        "exposed PA, as a matched comparison. PLPP2 1/T and the 150/340 "
        "LPA to PA Km ratio of l11_plpp2 (PMID 9607309). "
        "Assumed: outer sphingomyelin lowers access hyperbolically with "
        "a 1 U midpoint, saturating outside calcium, buffered water, no "
        "acyl migration, and a dilute PLPP2 branch that neglects its "
        "occupancy by the dioleoyl PA and oleoyl LPA of l11_plpp2."
    )
    enzyme: Stock = reads_amount(U)
    pa: Stock = reads_amount(U)
    shield: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    half_shield = parameter(1 * U, within=(0.001, 1000))
    removal = parameter(1 / T, nonnegative=True)
    cleave = cycle(
        rate=turnover * enzyme * pa / ((half + pa) * (1 + shield / half_shield)),
        per_cycle=[move(1, pa, lyso), form(1, acid)], publish_extent=True,
    )
    _effective = (150 / 340) * lyso
    dephosphorylate = cycle(
        rate=removal * phosphatase * _effective / (_effective + 1 * U),
        per_cycle=[move(1, lyso, mono), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "outside_secreted_pla2g2a", U)
lyso = cell.stock(cytosol, "outside_1_palmitoyl_lpa", U)
mono = cell.stock(cytosol, "outside_1_palmitoylglycerol", U)
route = SecretedSn2Cleavage(
    enzyme=active, pa=pa, shield=sphingomyelin, lyso=lyso, acid=oleate,
    phosphatase=plpp2, mono=mono, pi=phosphate,
).named("l10_pla2g2a_exposed_pa")
# The LPAR6 ligand of l09_lpar6 is a 2-oleoyl tracer. Keep this 1-acyl
# species apart. Receptors preferring 1-acyl LPA are not in the cell yet.
parts: tuple[Component, ...] = (
    route,
    Access(pool=lyso).named("l10_outside_1_palmitoyl_lpa_access"),
    synthesis(active, 0 * U / T, source="Optional secreted group IIA cohort. No secretion route modeled."),
    degradation(active, 0.05 / T, source="Borrow the LIPH 20 T surface residence as outside clearance."),
)
start: dict[Stock, Quantity] = {active: 0 * U, lyso: 0 * U, mono: 0 * U}
