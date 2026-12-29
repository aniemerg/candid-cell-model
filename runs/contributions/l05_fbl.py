"""P22087 RHEA:50904, PMID 24352239 identifies human H2A Q104.
PMID 30540930 connects deacetylated FBL to rDNA transcription during
interphase. Count only the competent nucleolar fraction. Supply one
Q104 site per participating rDNA nucleosome in the optional wrapping
scenario. These are site labels independent of the K119ub inventory.
No change in histone number. Ignore mark turnover over this pulse.

Assume local Q104 methylation increases promoter exposure, a coarse
proxy for transcriptional permissiveness. At 1 U marked sites add
0.1/T to the spontaneous opening rate of l07_wrapping. Assume 1/T
methylation at 4 U SAM and unit FBL. Neither rate was measured."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow, move
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_wrapping import wrapped
from runs.contributions.l07_sl1 import sl1_ready


class RibosomalChromatin(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    wrapped: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    exposure = parameter(0.1 / (U * T), nonnegative=True)
    methylate = cycle(rate=activity * active * site * sam,
                      per_cycle=[move(1, site, marked), move(1, sam, sah)],
                      publish_extent=True)
    expose = flow(source=wrapped, target=ready, rate=exposure * marked * wrapped,
                  publish_total=True)


active = cell.stock(nucleus, "deacetylated_nucleolar_fbl", U)
site = cell.stock(nucleus, "rdna_h2a_q104", U)
marked = cell.stock(nucleus, "rdna_h2a_q104me", U)
reaction = RibosomalChromatin(
    active=active,
    site=site,
    marked=marked,
    sam=sam,
    sah=sah,
    wrapped=wrapped,
    ready=sl1_ready,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    site: 0 * U,
    marked: 0 * U,
}
