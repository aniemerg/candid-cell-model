"""R-HSA-265424. Blood 114:49 (2009) reports N-terminal
thrombin-cleaved osteopontin binding alpha9 and alpha4 beta1 in
a marrow context. PMID 10673366 supports the same fragment for
activated alpha5 beta1. Select alpha9 and alpha4 here. Preserve
both products and keep the MMP-derived pool separate. Assume
buffered water, one cut per available substrate per T at unit
active enzyme and 2 T contact residence as for intact SPP1.
Vary extracellular protease at equal SPP1. Compare MMP3 access
and VCAM1 occupancy. Each contact retains one talin."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation
from runs.contributions.l05_itga9 import attached
from runs.contributions.l01_jam2 import engaged
from runs.contributions.l09_spp1 import intact
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l09_turnover import Access


class OsteopontinProcessing(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=activity * enzyme * intact,
                per_cycle=[spend(1, intact), form(1, amino), form(1, tail)], publish_extent=True)


enzyme = cell.stock(cytosol, "external_active_thrombin", U)
amino = cell.stock(cytosol, "thrombin_spp1_amino", U)
tail = cell.stock(cytosol, "thrombin_spp1_tail", U)
reaction = OsteopontinProcessing(
    enzyme=enzyme,
    amino=amino,
    tail=tail,
    intact=intact,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=amino).named("thrombin_spp1_access"),
    synthesis(enzyme, 0 * U / T, source="Only a supplied active extracellular pulse."),
    degradation(enzyme, 0.1 / T, source="Assume effective 10 T clearance."),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    amino: 0 * U,
    tail: 0 * U,
}

class CleavedSppContact(MatrixContact):
    source = __doc__


for label, receptor in (("a9", attached), ("a4", engaged)):
    held = cell.stock(cytosol, f"thrombin_spp1_{label}_beta1_talin", U)
    start[held] = 0 * U
    parts += (
        CleavedSppContact(receptor=receptor, matrix=amino, bound=held).named(
            f"cleaved_spp1_{label}"
        ),
    )
