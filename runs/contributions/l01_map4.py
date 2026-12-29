"""Compare soluble dimer return and IFT74 loading after equal MAP4
pulses at different MARK1 levels. Count each protected dimer once,
outside the available polymer pool, and each MAP4 as free, bound or
phosphorylated. No extra tubulin supply or GTP turnover on unmasking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_mark1 import kinase
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MapFourProtection(Component):
    source = (
        "PMID 8631898, p110 MARK releases MAP4 from microtubules in vitro. "
        "PMID 10542369 supports cellular destabilization. Assign to MARK1 "
        "as a family proxy. Assume one effective dimer footprint per MAP4, "
        "inaccessible to turnover and other polymer consumers while bound. "
        "Borrow l07_mark1 unit capture, 2 T residence and 1 T transfer at "
        "unit enzyme and ATP. One representative phosphate blocks return "
        "on this short interval. No site specificity assumed."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * free * exposed,
                 per_cycle=[move(1, exposed, protected), spend(1, free)])
    detach = cycle(rate=release * protected,
                   per_cycle=[move(1, protected, exposed), form(1, free)])
    mark = cycle(rate=activity * enzyme * protected * atp,
                 per_cycle=[move(1, protected, exposed), form(1, modified), move(1, atp, adp)],
                 publish_extent=True)


free = cell.stock(cytosol, "available_map4", U)
protected = cell.stock(cytosol, "map4_protected_dimer", U)
modified = cell.stock(cytosol, "mark_phosphorylated_map4", U)
parts: tuple[Component, ...] = (
    MapFourProtection(enzyme=kinase, free=free, exposed=polymer, protected=protected,
                      modified=modified, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, protected, modified)}
