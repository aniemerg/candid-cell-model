"""Competing H2A.Z K7 marks on the existing SRCAP cohort.

Q8TBK2, PMC3592903 supports SETD6 monomethylation of H2A.Z K7.
PMC9296491 supports K7 acetylation by TIP60 in mouse cells. Model
mutually exclusive forms of this residue. Assume both enzymes access
deposited dimers and that both marks persist through ANP32E eviction
and SRCAP reuse. Do not infer altered exchange rates. Use rapid
nucleocytosolic acetyl-CoA exchange outside the reserved H4 budget.

At equal CFDP1 pulse vary SETD6. Less K7 available to TIP60 can spare
acetyl donor for NAA80. Count deposited, held and free dimers across
all three mark states and count every deposited form against canonical
positions. One SAH per methylated and one CoA per acetylated dimer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l01_naa80 as acetyl, l07_h2az_return as recovery, l10_srcap as swap
from runs.contributions.l07_h4 import kat5
from runs.contributions.l07_k18 import K18Writing
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus, h2a
from runs.protein_turnover import synthesis, degradation


class K7Transfer(K18Writing):
    source = "Assume equal dilute transfer at 0.3/(U² T) for the two K7 writers. Buffer protons."


class MarkedExtraction(Component):
    source = "Match l07_h2az_return at 1/(U T) and 2 T residence. Refill stays with that module."
    extractor: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    remove = cycle(rate=capture * extractor * deposited,
                   per_cycle=[spend(1, extractor), move(1, deposited, held), form(1, gap)])
    release_dimer = cycle(rate=release * held, per_cycle=[move(1, held, free), form(1, extractor)])


enzyme = cell.stock(nucleus, "active_setd6", U)
start: dict[Stock, Quantity] = {enzyme: 0.5 * U}
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0.05 * U / T, source="Assume balanced delivery at 0.5 U."),
    degradation(enzyme, 0.1 / T, source="Match nuclear TIP60 lifetime."),
    RemodelerAccess(pool=swap.deposited).named("deposited_h2az_access"),
)
for label, writer, donor, spent in (("me1", enzyme, sam, sah), ("ac", kat5, acetyl.donor, acetyl.coa)):
    deposited, held, free = (
        cell.stock(nucleus, stage + "_h2az_k7_" + label, U) for stage in ("deposited", "anp32e", "free")
    )
    start.update({deposited: 0 * U, held: 0 * U, free: 0 * U})
    parts += (
        K7Transfer(enzyme=writer, acceptor=swap.deposited, marked=deposited,
                   donor=donor, coa=spent).named("write_h2az_k7_" + label),
        MarkedExtraction(extractor=recovery.extractor, deposited=deposited, held=held,
                         free=free, gap=recovery.gap).named("evict_h2az_k7_" + label),
        swap.SRCAPExchange(active=swap.active, canonical=h2a, variant=free, displaced=swap.displaced,
                           deposited=deposited, atp=atp_c, adp=adp_c, pi=phosphate_c).named("reuse_h2az_k7_" + label),
    )


# SETD6 (UniProt Q8TBK2, RHEA:51736) supplies the nucleus pool read by K7Transfer.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "SETD6", enzyme, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
