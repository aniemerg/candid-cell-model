"""Matrix GTP closes GLUD1 and ADP reopens it, for both reaction directions.

Reactome R-HSA-70589 with R-HSA-70600. The reversible reaction on
NAD(H) and NADP(H) is already carried by l10_glud1, l03_glud2 and
l03_glud_nadp, which held GTP implicit. Add that regulator. PMID
11903050, purified human enzyme: GTP is the major inhibitor with a
half-maximal dose of 42 nM, ADP and leucine activate, and the two
nucleotides use separate sites. PMID 12054821 shows that the open
form cannot bind GTP while ADP binding favors opening. GLUD2 is
largely resistant to GTP (Plaitakis et al. 2000, J Neurochem
75:1862) and stays ungated.

Limits. Besides substrates and cofactor, the free share of GLUD1,
set by matrix GTP against matrix ADP. Next uses. A GTP rise closes
enzyme, so less glutamate is oxidized, less 2-oxoglutarate, NADH
and ammonium reach the cycle, complex I and CPS1, and more glutamate
stays for EARS2. Amination slows by the same share. AK3, MOCS1 and
matrix translation factors move GTP and so move this gate. ADP-
ribosylation and AMPylation act on open enzyme only.

Rest state. At the default 1 U GTP and 1 U ADP one unit is open and
one closed. l10_glud1 now supplies both units, so open enzyme and
all existing fluxes start where they were. GTP is read, not held.
The enzyme unit is not copy scaled, and holding one GTP per unit
would empty the illustrative matrix pool. Compare glutamate use and
ammonium at 0.5, 1 and 2 U matrix GTP, or after an ADP rise.
Implemented from the equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_m
from runs.contributions.l10_glud1 import active, retirement
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PurineGate(Component):
    source = (
        "PMID 11903050 and 12054821. Direction and antagonism are "
        "measured in vitro. The magnitude is not transferred, because "
        "the 42 nM dose was read without ADP and free matrix GTP is not "
        "calibrated here. Assume half of GLUD1 closed at 1 U GTP and "
        "1 U ADP. Closing 0.5/(U T) in GTP. Opening 0.25/T, doubled at "
        "the 1 U ADP midpoint that l10_glud1 uses for activation. "
        "Nondepleting nucleotide binding. Rates stay inside the 2/T "
        "access ceiling on open GLUD1 up to about 4 U GTP. ATP at the "
        "GTP site is left implicit. Leucine acts in l03_glud1_leucine."
    )
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    closing = parameter(0.5 / (U * T), nonnegative=True)
    opening = parameter(0.25 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    close = flow(source=opened, target=closed, rate=closing * opened * inhibitor)
    reopen = flow(source=closed, target=opened,
                  rate=opening * closed * (1 + activator / half))


closed = cell.stock(matrix, "gtp_closed_glud1", U)
parts: tuple[Component, ...] = (
    PurineGate(opened=active, closed=closed, inhibitor=gtp,
               activator=adp_m).named("l10_glud1_gtp_gate"),
    Access(pool=closed).named("l10_glud1_gtp_closed_access"),
    degradation(closed, retirement, source="Retire closed GLUD1 at the open rate of l10_glud1."),
)
# Resting share at the default matrix GTP and ADP. Supplied by l10_glud1.
start: dict[Stock, Quantity] = {closed: 1 * U}
