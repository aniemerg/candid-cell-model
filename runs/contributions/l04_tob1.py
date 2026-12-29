"""P50616 and PMID 21336257 support TOB1 recruitment of CAF1 to
CPEB3 for accelerated deadenylation. Apply this to the optional
basal neuronal GRIA2 cohort (PMC1618119). Assume TOB1 can dock
preloaded with CNOT7. Only committed RNA is shortened and each
adaptor is returned with CNOT7. No changes to other MessageDecay
instances, which use implicit deadenylation. As in l04_pan2 late
shortening, assume an 80 A starting tail and 12 A inactive endpoint,
water buffered. The RNA body remains intact.

Compare 0 and 1 U TOB1 with matched CPEB3 and GRIA2 for GluA2 chain
production and downstream GluA1 use. Count one CNOT7 and TOB1 per
pair and committed RNA. Include committed in CPEB3 and RNA totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_cpeb3 as cargo
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TargetedShortening(Component):
    source = "Borrow unit-pool 1 T recruitment and 1 T shortening from KHSRP processing."
    occupied: Stock = reads_amount(U)
    repressor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=binding * occupied * pair,
                    per_cycle=[move(1, occupied, committed), spend(1, pair)])
    shorten = cycle(rate=cleavage * committed,
                    per_cycle=[move(1, committed, inactive), form(1, repressor),
                               form(1, pair), form(68, nucleotide)], publish_extent=True)


tob1, cnot7, pair, committed, inactive = (
    cell.stock(cytosol, name, U) for name in (
        "available_tob1", "available_cnot7", "tob1_cnot7", "cpeb3_gria2_tob1_cnot7", "gria2_short_tail",
    )
)
parts: tuple[Component, ...] = (
    cargo.CapPartner(cap=tob1, partner=cnot7, occupied=pair).named("tob1_cnot7_capture"),
    Access(pool=cnot7).named("free_cnot7_access"),
    Access(pool=pair).named("tob1_cnot7_access"),
    Access(pool=cargo.held).named("cpeb3_gria2_access"),
    TargetedShortening(occupied=cargo.held, repressor=cargo.repressor, pair=pair,
                       committed=committed, inactive=inactive, nucleotide=amp),
    synthesis(cnot7, 0.1 * U / T, source="Assume 1 U free nuclease at baseline."),
    degradation(cnot7, 0.1 / T, source="Borrow free PARN lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {tob1: 0 * U, cnot7: 1 * U, pair: 0 * U, committed: 0 * U, inactive: 0 * U}
