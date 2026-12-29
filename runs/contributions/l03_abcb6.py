"""Optional erythroid precursor context with an accessible coproporphyrin III pulse.

Q9NP58, PMID 22655043 supports surface ABCB6 in red cells and argues
against requiring a mitochondrial heme synthesis step. Borrow outward
transport from mouse erythrocyte vesicles, Fig. 2d of
https://pmc.ncbi.nlm.nih.gov/articles/PMC4987512/ (WT vs null Vmax
59.4 vs 11.51 pmol/min/mg). Membrane mass and the mapping to U and T
are unknown. Model only the ABCB6 contribution. Oxidized CPIII is
distinct from coproporphyrinogen III, so leave heme supply unresolved.

Compare equal inside pulses with and without surface delivery and initial
dimers. Inside + exported is conserved. Each extent diverts ATP from
the sodium pump while preserving ATP + ADP in this reaction.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoproporphyrinExport(Component):
    source = (
        "Q9NP58 ATP hydrolysis row 699571. Assume two ATP per export, "
        "one per half transporter, with one effective ATP-dependent slow "
        "step and buffered water. At unit pools choose a 10 T cargo "
        "clearance time comparable to surface renewal. No basal ATPase."
    )
    dimers: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    export = cycle(
        rate=activity * dimers * inside * atp,
        per_cycle=[spend(1, inside), spend(2, atp), form(1, exported),
                   form(2, adp), form(2, pi)],
        publish_extent=True,
    )


surface = cell.stock(cytosol, "surface_abcb6_dimers", U)
inside = cell.stock(cytosol, "coproporphyrin_iii", U)
# Cumulative outward flux recorded on the cytosolic side of the boundary.
exported = cell.stock(cytosol, "exported_coproporphyrin_iii", U)
transport = CoproporphyrinExport(
    dimers=surface, inside=inside, exported=exported, atp=atp_c, adp=adp_c, pi=phosphate_c,
)
delivery = synthesis(
    surface, 0.1 * U / T, source="Assume net synthesis, assembly and insertion balance loss at 1 U.",
)
loss = degradation(surface, 0.1 / T, source="Assume 10 T mean lifetime as for surface TSPO2.")
parts: tuple[Component, ...] = (transport, delivery, loss)
start: dict[Stock, Quantity] = {surface: 1 * U, inside: 0 * U, exported: 0 * U}
