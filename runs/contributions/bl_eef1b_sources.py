"""Selectable, finite RNA inputs to the cytosolic eEF1B exchange unit.

Before constructing a fresh cell add the desired gene symbols from CHAINS
to runs.expression_sources.DETAILED. Without selection no message, free
protein loss or allocation is added here. Existing subunit starts in
l06_eef1b stay unchanged. EEF1D refers exclusively to short P29692-1
throughout this module. The long form has a separate nuclear owner.
No splicing ratio or constant RNA production is assumed.

PMID 35971611 reports a human trimer of heterotrimers. Use one alpha,
one short beta and one gamma per effective unit in R-HSA-156910.
Three such units correspond to one larger particle. Do not multiply
exchange rates by the number of domains or treat a single free chain
as an additional exchange enzyme. Only l06_eef1b assembles the unit.
Count each subunit once in its free pool, once per waiting chain if
applicable, and once per gef, docked or empty unit. The existing GDP
rebinding and GTP loading steps both recycle intact eEF1B. Bound chains
are protected for this finite pulse. No assembled-particle lifetime or
steady-state concentration is inferred.

The mature message pulse starts at an illustrative 0.05 U per selected
chain. Adjust messages[gene] via Run.changing for a different pulse.
Translation borrows a shared ribosome and returns it on completion even
after the message is inactivated. Borrow MessageDecay at 0.25/T and
Translation loading at 1/(U T). At a fixed 1 U of free ribosomes these
give a nominal integrated 0.2 U of chains before competition and loss.
Assume immediate competence or one first-order folding wait at 1/T.
Assembly and free-chain loss share a synthetic 2/T availability ceiling.

Assume 600 s per T for completion and loss conversions. The translated
residue count L is from reviewed human UniProtKB 2026_04. Mean translation
time L/v borrows 10 residues/s from U2OS reporters (PMID 27313040) or
13.8 residues/s from tagged POLR2A in HeLa cells (PMID 27597760 Fig. 5D).
Neither v nor the folding wait was measured on these subunits.
"""
from math import log

from cellmodel import T, U
from runs import expression_sources
from runs.contributions import l06_eef1b as exchange, translation
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


# Existing free chain, translated residues, borrowed residues/s,
# delayed competence, free loss per T and its evidence.
CHAINS = {
    # P24534, Reactome R-HSA-156926. Human eEF1B alpha, exchange domain.
    "EEF1B2": (
        exchange.alpha, 225, 10, False,
        log(2) / (6 * ((108.639 + 100.31) / 2)),
        'EEF1B2, PMID 29449567 Supplementary Data 2 row 1374. Nondividing primary human '
        'hepatocytes, 108.639 and 100.31 h protein half-lives. Transfer their '
        'arithmetic mean from total protein to the unassembled chain as an assumption. '
        'Six T per hour.'
    ),
    # P29692-1, Reactome R-HSA-156914. Short cytosolic eEF1B beta only. No contribution to nuclear deltaL.
    "EEF1D": (
        exchange.beta, 281, 10, False,
        1 / 10,
        'EEF1D P29692-1. No short-isoform protein lifetime assigned from bulk EEF1D. '
        'Assume a free-chain mean lifetime of 10 T.'
    ),
    # P26641, Reactome R-HSA-156925. Human eEF1B gamma, shared scaffold.
    "EEF1G": (
        exchange.gamma, 437, 10, False,
        log(2) / (6 * ((133.073 + 144.71) / 2)),
        'EEF1G, PMID 29449567 Supplementary Data 2 row 1377. Nondividing primary human '
        'hepatocytes, 133.073 and 144.71 h protein half-lives. Transfer their '
        'arithmetic mean from total protein to the unassembled chain as an assumption. '
        'Six T per hour.'
    ),
}

parts = ()
start = {}
messages = {}
translations = {}
losses = {}
for gene, (protein, length, speed, delayed, hazard, evidence) in CHAINS.items():
    if gene not in expression_sources.DETAILED:
        continue
    key = "eef1b_" + gene.lower() + "_pulse_"
    message = cell.stock(cytosol, key + "mrna", U)
    inactive = cell.stock(cytosol, key + "inactive", U)
    engaged = cell.stock(cytosol, key + "ribosomes", U)
    start.update({message: 0.05 * U, inactive: 0 * U, engaged: 0 * U})
    decay = translation.MessageDecay(message=message, inactive=inactive).named(key + "decay")
    product = protein
    if delayed:
        product = cell.stock(cytosol, key + "waiting", U)
        start[product] = 0 * U
        parts += (expression_sources.Delivery(incoming=product, ready=protein).named(key + "fold"),)
    chain = translation.Translation(
        message=message, free=translation.free, engaged=engaged, product=product,
        turnover=(600 * speed / length) / T,
    ).named(key + "translation")
    loss = degradation(protein, hazard / T, source=evidence)
    parts += (decay, chain, loss, Access(pool=protein).named(key + "access"))
    messages[gene] = message
    translations[gene] = chain
    losses[gene] = loss
