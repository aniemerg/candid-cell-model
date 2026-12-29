"""Transcription supplies the GMNC chain upstream of MCIDAS.

R-HSA-9960760, PMIDs 26778655 and 26395491. Use the observed
hierarchy in a permissive multiciliated precursor. Restrict the
template pulse to a low-Notch context. No direct human repressor
or measured threshold is established here. Approximate available
template by the shared open fraction, assuming rapid export and
nuclear delivery. Translation replaces the zero-rate supply.

Compare 0 and 0.001 U effective GMNC promoter at fixed E2F4-DP1.
Follow ribosome allocation, free chains and MCIDAS expression with
competition from geminin. Dimer-bound material counts twice except
for the geminin heterodimer, which retains one GMNC. Message decay
and chain turnover remain separate.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, reads_amount
from runs import accessibility as ac
from runs.contributions import l07_gmnc_pair as g, l07_foxj1 as f, transcription as tx, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class GmncTemplate(f.AirwayOutput):
    source = "R-HSA-9960760. Borrow open fraction and Pol II weighting from the airway branch."
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=f.AirwayOutput.message,
        rate=ac.elongation.turnover * f.AirwayOutput.productive
        * ac.recruitable.of(f.AirwayOutput.available, opened, closed)
        / (f.AirwayOutput.actb + f.AirwayOutput.aldh2 + 1 * U), publish_total=True,
    )


site = cell.stock(nucleus, "gmnc_permissive_promoter", U)
message = cell.stock(cytosol, "gmnc_mrna", U)
inactive = cell.stock(cytosol, "inactive_gmnc_mrna", U)
engaged = cell.stock(cytosol, "gmnc_ribosomes", U)
parts: tuple[Component, ...] = (
    GmncTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=site, message=message, opened=ac.opened, closed=ac.closed),
    tr.MessageDecay(message=message, inactive=inactive).named("gmnc_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=g.chain).named("translate_gmnc"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, message, inactive, engaged)}
