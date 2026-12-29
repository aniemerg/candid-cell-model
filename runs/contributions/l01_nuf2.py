"""Optional mitotic outer plate pulse after envelope breakdown.
Supply vacant MIS12 complexes instead of preassembled l01_knl.sites
or renewal-derived modules for these positions. Vary NUF2 and follow
dynactin capture and checkpoint template use. Each delivered module
retains one of each chain and one MIS12 complex through attachment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_knl import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NdcAssembly(Component):
    source = (
        "PMID 15961401, reconstituted human 1:1:1:1 NDC80 from "
        "HEC1-NUF2 and SPC24-SPC25 dimers. PMID 28012276 supports "
        "MIS12 docking. Assume stable assembly over one mitotic pulse "
        "and 1 T per step at unit inputs, matching l01_knl capture. "
        "Exclude additional direct CENP-T binding sites."
    )
    hec: Stock = reads_amount(U)
    nuf: Stock = reads_amount(U)
    spc24: Stock = reads_amount(U)
    spc25: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    mis: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    joining = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    pair_head = cycle(rate=association * hec * nuf,
                      per_cycle=[spend(1, hec), spend(1, nuf), form(1, head)])
    pair_base = cycle(rate=association * spc24 * spc25,
                      per_cycle=[spend(1, spc24), spend(1, spc25), form(1, base)])
    combine = cycle(rate=joining * head * base, per_cycle=[move(1, head, tetramer), spend(1, base)])
    dock = cycle(rate=recruitment * tetramer * mis,
                 per_cycle=[move(1, mis, ready), spend(1, tetramer)], publish_extent=True)


hec, nuf, spc24, spc25, head, base, tetramer, mis = cohort = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_hec1", "free_nuf2", "free_spc24", "free_spc25", "hec1_nuf2", "spc24_spc25",
        "assembled_ndc80", "vacant_mis12_complex",
    )
)
parts: tuple[Component, ...] = (
    NdcAssembly(hec=hec, nuf=nuf, spc24=spc24, spc25=spc25, head=head, base=base,
                tetramer=tetramer, mis=mis, ready=sites),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in cohort}
