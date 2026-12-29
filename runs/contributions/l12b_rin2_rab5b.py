"""RIN2 reloads Rab5B on a bare endocytic patch and lingers on its product.

UPB-P61020-Q8WYP3 (UniProtKB 2026_04, P61020 and Q8WYP3 SUBUNIT and
FUNCTION, citing PMID 11733506, Saito 2002). RIN2 is a homotetramer,
probably two parallel dimers joined antiparallel. It binds RAB5B with a
much higher affinity for the GTP form, binds no other Rab tested, may
act as a RAB5B exchange factor and is a Ras effector. The abstract of
PMID 11733506 could not be retrieved in this pass, so the curated
UniProt statements are the source used.

Enzyme, state and substrate: the RIN2 tetramer is the exchange factor,
Rab5B-GDP is its substrate and the GTP-bound product keeps RIN2. So
exchange passes through a product complex, and release of RIN2 from
GTP-Rab5B limits how fast one tetramer can act again. The primed patch
then fuses through l11_rab5c or is reset by SGSM3 as before.

Reconcile locations: cytosolic RIN2 is recruited to membrane Rab5B on
the uncoated patch that l11_sgsm3 leaves after a GAP reset, the same
place Rabex5 reloads. With no bare patches RIN2 has nothing to do.

Not modeled: Ras-GTP recruitment of RIN2, and capture of patches that
are already primed. The consequence of that capture for fusion or GAP
access is unknown, not zero. Hepatocyte RAB5B half-lives of 54.442 and
55.505 h (PMID 29449567 Data 2 row 3828) are not applied. Rab5B stays
the closed pulse of l11_rab5c.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rab5c import gdp, gtp, inactive_b, primed_b
from runs.contributions.l11_sgsm3 import bare
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProductLimitedExchange(Component):
    source = (
        "Q8WYP3, PMID 11733506. One tetramer and one Rab5B per patch, "
        "assumed. Borrow the unit-input 1/T reload that l11_sgsm3 gives "
        "Rabex5 on the same patch. Assume a 2 T dwell on GTP-Rab5B to "
        "stand for the stronger binding to that form. No affinity or "
        "exchange rate is taken from the source. One GTP in and one "
        "GDP out per exchange. The tetramer is returned intact."
    )
    gef: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    exchange = cycle(
        rate=loading * gef * patch * resting * donor,
        per_cycle=[move(1, patch, held), spend(1, gef), spend(1, resting),
                   move(1, donor, displaced)],
        publish_extent=True,
    )
    release = cycle(rate=off * held, per_cycle=[move(1, held, primed), form(1, gef)])


gef = cell.stock(cytosol, "available_rin2_tetramer", U)
held = cell.stock(cytosol, "rin2_rab5b_gtp_patch", U)
parts: tuple[Component, ...] = (
    ProductLimitedExchange(gef=gef, patch=bare, resting=inactive_b, held=held, primed=primed_b,
                           donor=gtp, displaced=gdp).named("l12b_rin2_rab5b_exchange"),
    # Exchange and retirement both draw on free RIN2. The patch, Rab5B and
    # GTP pools keep the policies their modules already publish.
    Access(pool=gef).named("l12b_rin2_access"),
    synthesis(gef, 0 * U / T, source="Optional membrane-accessible RIN2 pulse."),
    degradation(gef, 0.1 / T, source="Borrow the 10 T free lifetime used for RIN3 and SGSM3."),
)
# Compare early patch arrival and GTP draw at equal SGSM3 with RIN2,
# Rabex5 or both. Count held in the patch, Rab5B and RIN2 totals. Held
# RIN2 is not retired. No RIN2 by default: unknown here, not zero.
start: dict[Stock, Quantity] = {gef: 0 * U, held: 0 * U}
