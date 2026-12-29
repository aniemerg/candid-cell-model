"""UPB-P35080-Q5BKX5. Profilin II presents immature actin to ACTMAP.

PMID 36173861 (Haahr et al. 2022, Science; human cells and Actmap
knockout mice) identifies ACTMAP as the protease that removes
N-acetylmethionine from cytoplasmic actin. The UniProt Q5BKX5 record
built on that study lists ACTMAP binding to PFN1 and PFN2 and states
that the contact may facilitate efficient cleavage of immature actin.
The profilin detail is taken from that record, not from the abstract,
and neither gives a rate or a fold change.

l12_actmap left profilin implicit. Resolve it for profilin II: free
cytosolic PFN2 (l01_pfn2) reversibly captures the folded N-acetyl-Met
ACTB precursor (l12_actmap), and ACTMAP cleaves the presented
precursor, releasing PFN2, one N-acetylmethionine and one exposed
ACTB for NAA80 (l01_naa80). Direct cleavage of free precursor in
l12_actmap stays as the route that absorbs PFN1 and any unassisted
activity. PFN2 holding precursor is unavailable to mature ACTB monomer
and to PIP2 (l01_pfn2), so a precursor pulse shifts both partitions.

Assumed: PFN2 captures the precursor at the 0.2/(U T) and 2 T that
l01_pfn2 uses for mature monomer. Presented precursor is cleaved at
2/(U T), twice the direct 1/(U T), to express the facilitation the
record proposes. Set it to 1/(U T) for no facilitation. PFN2 leaves
at cleavage, although NAA80 may also act on profilin-bound actin.
The enzyme is retained and water is buffered. Count one PFN2 and one
ACTB chain with its acetyl-Met in the presented state.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import substrate
from runs.contributions.l01_pfn2 import ProfilinTwoCapture, free
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_actmap import acetylmet, active, precursor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PrecursorCapture(ProfilinTwoCapture):
    source = (
        "Borrow l01_pfn2 mature-monomer values for the immature chain: "
        "0.2/(U T) capture and 0.5/T release. The effect of the "
        "N-terminal acetyl-Met on profilin affinity is unknown."
    )


class PresentedProcessing(Component):
    source = (
        "Q5BKX5 RHEA:74571, PMID 36173861. Assumed 2/(U T) at unit "
        "ACTMAP and presented precursor against 1/(U T) direct in "
        "l12_actmap. The twofold gain is illustrative and replaceable."
    )
    enzyme: Stock = reads_amount(U)
    presented: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    cleavage = parameter(2 / (U * T), nonnegative=True)
    excise = cycle(rate=cleavage * enzyme * presented,
                   per_cycle=[spend(1, presented), form(1, carrier), form(1, exposed),
                              form(1, released)],
                   publish_extent=True)


presented = cell.stock(cytosol, "pfn2_actb_n_acetyl_met", U)
parts: tuple[Component, ...] = (
    PrecursorCapture(receptor=free, sites=precursor,
                     occupied=presented).named("l01b_actmap_pfn2_capture"),
    Access(pool=presented).named("l01b_actmap_pfn2_presented_access"),
    PresentedProcessing(enzyme=active, presented=presented, carrier=free, exposed=substrate,
                        released=acetylmet).named("l01b_actmap_pfn2_processing"),
)
# Compare exposed ACTB for NAA80, PFN2 on mature monomer and PFN2 on PIP2
# across PFN2 supply at equal precursor pulses. Implemented and
# parse-checked only, not yet run.
start: dict[Stock, Quantity] = {presented: 0 * U}
