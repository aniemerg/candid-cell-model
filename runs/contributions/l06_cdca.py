"""Human-GEM 2.2 MAR01729 Q06520, PMID 19131563. Optional hepatic
cytosolic pulse of free chenodeoxycholate after uptake. Keep distinct
from the peroxisomal CoA ester and glycine conjugate. Pool mono-sulfate
positions. Compare taurolithocholate capture and BPNT1 use as this
pulse rises. Count one bile acid in each occupied site and one PAPS
per PAP and sulfate conjugate formed. Protons buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_sult2a1 import active, pap, paps
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BileAcidCapture(Component):
    source = (
        "Borrow l05_tlca capture, escape and 1/T transfer with 1 U "
        "PAPS and PAP scales. Assume rapid nucleotide exchange and "
        "equal binding scales pending unconjugated acid kinetics. "
        "Forward only per Human-GEM MAR01729."
    )
    enzyme: Stock = reads_amount(U)
    bile: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    capture = parameter(1/(U*T), nonnegative=True)
    escape = parameter(1/T, nonnegative=True)
    turnover = parameter(1/T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * bile,
                 per_cycle=[move(1, enzyme, complexed), spend(1, bile)])
    release = cycle(rate=escape * complexed,
                    per_cycle=[move(1, complexed, enzyme), form(1, bile)])
    transfer = cycle(rate=turnover * complexed * donor / (1 * U + donor + spent),
                     per_cycle=[move(1, complexed, enzyme), move(1, donor, spent),
                                form(1, product)], publish_extent=True)


cdca, held, sulfate = (cell.stock(cytosol, name, U) for name in (
    "chenodeoxycholate", "sult2a1_cdca", "sulfochenodeoxycholate",
))
parts: tuple[Component, ...] = (
    BileAcidCapture(enzyme=active, bile=cdca, complexed=held, product=sulfate, donor=paps, spent=pap),
    Access(pool=held).named("sult2a1_cdca_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cdca, held, sulfate)}
