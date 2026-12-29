"""A0A3G1DIU6, the MT-RNR2-encoded peptide SHLP2. Its client is
misfolding amylin (IAPP).

PMID 28798389 (in vitro, thioflavin T, seeding and co-sedimentation
with synthetic peptides): SHLP2 and a humanin analog inhibit IAPP
misfolding at substoichiometric amounts, block amyloid seeding and
bind misfolded seeds rather than sequestering monomer. No rate or
affinity from those assays is mapped to U.

Substoichiometric action fits capping of templating ends, which is
how it is coded. Outside amylin, the ligand of the AMY1 and AMY3
receptors, is drawn into fibril mass at ends, one monomer per
elongation, with the end retained. SHLP2 holds one end reversibly
and a held end does not elongate. Released ends template again.
So with seeds present, SHLP2 keeps monomeric amylin available for
receptor occupancy and Gs exchange, and without seeds it does
nothing.

Ends exist only as a scenario pulse. Primary nucleation and fibril
breakage are not coded, so the end count never grows by itself.
That limits this to a seeded comparison and understates spreading.
SHLP2 arrival is conditional at zero. Its mitochondrial complex I
contact (PMID 38167865) is not modeled. Count amylin across free,
receptor-bound and fibril forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_amy3 import amylin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SeededGrowth(Component):
    source = (
        "Assumed rates. Elongation 1/(U T) at unit ends and dilute "
        "monomer. Capping at a unit encounter with a 10 T hold, "
        "long enough to matter at amounts well below monomer. Ends "
        "are read and retained in elongation."
    )
    monomer: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    mass: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    elongation = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    elongate = cycle(rate=elongation * ends * monomer,
                     per_cycle=[move(1, monomer, mass)], publish_extent=True)
    block = cycle(rate=capture * cap * ends,
                  per_cycle=[move(1, ends, capped), spend(1, cap)], publish_extent=True)
    unblock = cycle(rate=off * capped,
                    per_cycle=[move(1, capped, ends), form(1, cap)])


shlp2, ends, mass, capped = states = tuple(cell.stock(cytosol, name, U) for name in (
    "external_shlp2", "amylin_fibril_ends", "amylin_fibril_monomer_equivalents",
    "shlp2_capped_amylin_fibril_ends",
))
parts: tuple[Component, ...] = (
    Access(pool=shlp2).named("l02_shlp2_access"),
    # SHLP2 and proSAAS (l02_prosaas) both hold free ends.
    Access(pool=ends).named("amylin_fibril_ends_access"),
    SeededGrowth(monomer=amylin, ends=ends, mass=mass, cap=shlp2,
                 capped=capped).named("l02_shlp2_amylin_seeding"),
    synthesis(shlp2, 0 * U / T, source="Conditional release of SHLP2 peptide."),
    degradation(shlp2, 0.1 / T, source="Assume a 10 T free peptide lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
