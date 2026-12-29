"""Renal matrix context, O94925 isoform 1 (KGA), RHEA:15889.

PMID 22049910 reports apparent glutamine Km 1.9 mM for isoform 1
versus 1.4 mM for isoform 3. Use only the KGA value at an assumed
1 mM glutamine per U. Treat accessible phosphate as a retained
activator, independent of substrate affinity for this approximation.
One nitrogen stays in glutamate and one enters matrix ammonium.
EARS2 and GLUD1 see the same product. Supply matrix glutamine directly
without assigning a transporter or coexpressing hepatic CPS1 by default.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import translation as tr
from runs.contributions.l09_turnover import Access
from runs.contributions.l01_nit2 import ammonium
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class KidneyGlutaminase(Component):
    source = (
        "Assume a 1 U phosphate midpoint and residual basal fraction "
        "0.1 for intact imported sites. Choose one turnover per T at "
        "saturation to allow comparable glutamate delivery and GLUD1 "
        "demand. Buffer water. Do not debit the glutamine tRNA stock."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    basal = parameter(0.1, within=(0, 1))
    _fraction = (basal * (1 * U) + activator) / (1 * U + activator)
    hydrolysis = cycle(
        rate=turnover * enzyme * _fraction * substrate / (1.9 * U + substrate),
        per_cycle=[spend(1, substrate), form(1, amino), form(1, nitrogen)], publish_extent=True,
    )


class MatrixImport(Component):
    source = (
        "Completed KGA is a cytosolic precursor until it enters the "
        "matrix. Assume first-order entry at 4/T, fast against the 1 T "
        "completion step, so an uncontested pulse arrives almost as it "
        "did when translation fed the matrix directly. Translocase "
        "capacity, membrane potential, ATP and presequence removal are "
        "implicit. The precursor carries its one policy here because "
        "import and caytaxin capture in l12b_gls_atcay both draw on it: "
        "proportional grants under eight pool turnovers per T, "
        "illustrative, binding only when combined demand exceeds it."
    )
    precursor: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    entry = parameter(4 / T, nonnegative=True)
    ceiling = parameter(8 / T, nonnegative=True)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)
    arrive = flow(source=precursor, target=sites, rate=entry * precursor, publish_total=True)


message = cell.stock(cytosol, "gls_kga_mrna", U)
engaged = cell.stock(cytosol, "gls_kga_ribosomes", U)
precursor = cell.stock(cytosol, "gls_kga_precursor", U)
active = cell.stock(matrix, "gls_kga_sites", U)
glutamine = cell.stock(matrix, "glutamine", U)
# One catalytic subunit per completed translation. Association assumed fast.
production = tr.Translation(message=message, free=tr.free, engaged=engaged,
                            product=precursor).named("translate_kga")
entry = MatrixImport(precursor=precursor, sites=active).named("import_kga")
reaction = KidneyGlutaminase(enzyme=active, substrate=glutamine, activator=phosphate,
                             amino=glutamate, nitrogen=ammonium)
parts: tuple[Component, ...] = (
    production, entry, reaction,
    degradation(active, 0.05 / T, source="Borrow GLUD1 lifetime of 20 T."),
    # Loss above and the SIRT5-reversible succinylation in l03b_sirt5_gls
    # both draw on the matrix sites, so the owner carries one policy.
    Access(pool=active).named("gls_kga_sites_access"),
)
start: dict[Stock, Quantity] = {
    message: 0 * U, engaged: 0 * U, precursor: 0 * U, active: 0 * U, glutamine: 0 * U,
}
