"""Conditional free L30 exchange on the GPX1 SECIS.

PMID 23777426, purified L30 inhibits UGA recoding in vitro with SBP2
competition. Extrapolate to human GPX1 as an illustrative competition,
without treating integral 60S L30 as free. Resolve exchange before the
existing EEFSEC step. A held particle retains one ribosome and one extra
L30, but no Sec-tRNA. The displaced SBP2 returns to an implicit excess
pool. On L30 release assume immediate reoccupation by SBP2. Prolonged
waiting here does not imply translation failure or ribosome damage.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_eefsec import waiting
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SecisExchange(Component):
    source = (
        "Assume rapid equilibrium of SBP2 with empty sites and lump "
        "its transient loss into L30 capture. Match EEFSEC 1/T hazard "
        "at unit inputs. Assume 1 T pause per binding event."
    )
    protein: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    compete = cycle(rate=association * protein * accessible,
                    per_cycle=[move(1, accessible, held), spend(1, protein)],
                    publish_extent=True)
    restore = cycle(rate=off * held,
                    per_cycle=[move(1, held, accessible), form(1, protein)])


free = cell.stock(cytosol, "unassembled_rpl30", U)
held = cell.stock(cytosol, "gpx1_rpl30_secis_80s", U)
parts: tuple[Component, ...] = (
    SecisExchange(protein=free, accessible=waiting, held=held),
    Access(pool=free).named("rpl30_access"),
    Access(pool=waiting).named("gpx1_secis_access"),
    synthesis(free, 0 * U / T, source="Only an optional extraribosomal L30 pulse."),
    degradation(free, 0.2 / T, source="Borrow cytosolic RPL27A loss. Total hepatocyte hours lack T mapping."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
