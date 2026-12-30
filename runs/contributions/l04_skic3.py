"""Q6PGP7, PMCID PMC8860381. Adopt the SKI2:SKI3:SKI8 1:1:2
architecture (also PMC2144600) for human complex CPX-2736.
Represent SKIC3 as scaffold with two WDR61 units. Assume scaffold-first
assembly and stable incorporation. Free SKIC2 here is an assembly
precursor. Existing l04_dis3l owns assembled SKI retirement and
productive ATP turnover. No duplicate RNA or ATP flux.

Compare 0 and 1 U extra SKIC3 with 1 U SKIC2 and 2 U SKIC8 for
ALDH2 movement into XRN1 versus DIS3L. Count one scaffold and two
SKIC8 per intermediate and final particle, with the basal pool separate
when accounting for supplemental assembly extent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l04_dis3l import ski
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import degradation, synthesis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SkiAssembly(Component):
    source = "Assume 1 T assembly per step at one U SKIC2 and SKIC3, two U SKIC8."
    helicase: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    wd: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    pairing = parameter(0.25 / (U * U * T), nonnegative=True)
    incorporation = parameter(1 / (U * T), nonnegative=True)
    organize = cycle(rate=pairing * scaffold * wd * wd,
                     per_cycle=[spend(1, scaffold), spend(2, wd), form(1, intermediate)])
    complete = cycle(rate=incorporation * intermediate * helicase,
                     per_cycle=[spend(1, intermediate), spend(1, helicase), form(1, assembled)],
                     publish_extent=True)


skic2, skic3, skic8, scaffold = (
    cell.stock(cytosol, name, U) for name in
    ("unassembled_skic2", "available_skic3", "available_skic8", "skic3_two_skic8")
)
parts: tuple[Component, ...] = (
    SkiAssembly(helicase=skic2, scaffold=skic3, wd=skic8, intermediate=scaffold, assembled=ski),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (skic2, skic3, skic8, scaffold)}

# Preserve the former 0.1 U/T delivery ceiling in subunit equivalents
# before unassembled loss. Existing SKI is retained at time zero.
# Compare limiting SKIC8 with matched other supplies for basal DIS3L
# assistance versus SKI7 recruitment. No extra turnover of bound subunits.
for subunit, copies in ((skic2, 1), (skic3, 1), (skic8, 2)):
    parts += (
        Access(pool=subunit).named("ski_access_" + subunit.key.replace(".", "_")),
        synthesis(subunit, copies * 0.1 * U / T, source="Scale old complex input by CPX-2736 copy number."),
        degradation(subunit, 0.1 / T, source="Assume free lifetime equals assembled SKI lifetime of 10 T."),
    )


# SKIC3 (UniProt Q6PGP7, GO:0055087) supplies the cytosol pool read by SkiAssembly.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "SKIC3", skic3, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
