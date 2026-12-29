"""Q15818. At matched surface GluA4 vary secreted NPTX1 and compare
GluA4 left free at the surface, GluA4 taken into endosomes, PRRT1
occupancy on the return route, and sodium entry. One unit of outside
NPTX1 stands for one assembly that holds one GluA4 tetramer by its
N-terminal domain and returns it unchanged.

Two kinds of evidence are kept apart. Physical interaction: the
NPTX1 pentraxin domain binds the GluA4 N-terminal domain.
Demonstrated change: GluA4 clustering and synaptic recruitment, with
less of both when NPTX1 is removed. No change in conductance per
channel is shown, so a clustered tetramer conducts with the same
coefficient as a free one, and the only modeled effect is that it
stays at the surface outside the uptake route.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, reads_amount
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l12_gria4 import channel, receptor, surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SynapticHold(TransContact):
    source = (
        "PMID 17610819 (Sia 2007, rodent neurons and heterologous "
        "cells) NP1 binds the GluR4 N-terminal domain, clusters GluR4 "
        "and is needed for its synaptic recruitment. UniProt Q15818, "
        "homo- or hetero-oligomer with NPTXR, by similarity. No "
        "affinity or residence time is reported. Assumed: one NPTX1 "
        "assembly per tetramer, 1/(U T) capture and 2 T residence "
        "from the borrowed contact class, and no uptake of a held "
        "tetramer, which is how recruitment is represented here. "
        "Applying it to the GluA4 homomer cohort follows the paper's "
        "subunit. NPTX2 and NPTXR partners are not resolved."
    )


class ClusteredEntry(Component):
    source = (
        "No measurement shows NPTX1 changing channel gating. Reuse the "
        "l12_gria4 sodium coefficient per surface tetramer unchanged, "
        "so held and free receptors conduct alike under the same "
        "averaged glutamate drive. Other permeant ions omitted as there."
    )
    held: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    influx = flow(source=outside, target=inside, rate=channel.drive * held * outside,
                  publish_total=True)


# Owned here: outside NPTX1 and the held tetramer. Surface GluA4 keeps
# its owner (l12_gria4), where its one policy gria4_surface_access sits.
free = cell.stock(cytosol, "outside_nptx1_assembly", U)
held = receptor("nptx1_clustered")
parts: tuple[Component, ...] = (
    SynapticHold(receptor=surface, sites=free, occupied=held).named("l06_nptx1_glua4_hold"),
    ClusteredEntry(held=held, outside=sodium_out, inside=sodium_in).named("l06_nptx1_clustered_entry"),
    Access(pool=free).named("l06_nptx1_outside_access"),
    synthesis(free, 0 * U / T, source=(
        "Optional NPTX1 release. Secretion, glypican-4-triggered release "
        "and NPTXR anchoring are not resolved."
    )),
    degradation(free, 0.1 / T, source="Assume 10 T outside lifetime. Held form protected."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
