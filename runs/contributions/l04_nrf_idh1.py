"""R-HSA-9761844, PMID 22789539. Follow an NFE2L2-responsive
IDH1 fraction via the shared acetylated MAFG dimer, assuming
cofactors permissive. As for ME1 allow 0.001 U background weight
and lump processing and export. Select chains retained in cytosol.
The human hepatocyte total of about 1.37 million copies (PMID
35579278 EV2 Tab3 row 2673) cannot resolve peroxisomal partition,
active dimers or scale to U. Keep imported dimers separate.

Compare ME1 and NQO1 site access and NADPH at fixed NFE2L2 and
isocitrate with and without IDH1 sites. One dimeric transcription
factor per occupied site and two translated chains per new enzyme.
Preserve existing basal dimer supply and retirement. The sign of
NADPH exchange follows the shared reversible reaction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l10_idh1 as enzyme, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nrf_me1 import NrfElement
from runs.contributions.l07_mafg import pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class IdhAssembly(Component):
    source = "Assume stable pairing, 0.25/(U T) as for ME1 with identical chains."
    chain: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    k = parameter(0.25 / (U * T), nonnegative=True)
    assemble = cycle(rate=k * chain * chain,
                     per_cycle=[spend(2, chain), form(1, active)], publish_extent=True)


site = cell.stock(nucleus, "idh1_inducible_site", U)
bound = cell.stock(nucleus, "idh1_nfe2l2_mafg", U)
message, inactive, engaged, chain = cyt = tuple(cell.stock(cytosol, "idh1_" + k, U)
                                                for k in ("induced_mrna", "inactive", "ribosomes", "chain"))
parts: tuple[Component, ...] = (
    NrfElement(free=pair, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed).named("idh1_mafg"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("idh1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("idh1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("idh1_chain"),
    IdhAssembly(chain=chain, active=enzyme.idh1),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, bound, *cyt)}
