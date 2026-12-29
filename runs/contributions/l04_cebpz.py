"""Q03701, PMID 11306579. HSP-CBF coactivation of HSP70 reporter
requires intact NF-Y in both basal and heat shock conditions.
Use one effective CCAAT site per existing accessible HSPA1A locus.
Promoter-bound trimer recruits CEBPZ. Preserve ordinary HSF1 output
on both occupied states while adding a basal and inducible increment
only on the coactivated state. No extra locus or translation route.

Compare HSPA1A protein and NF-Y left for XBP1 at matched accessible
loci with varying CEBPZ. Sum locus, primed and active. The latter
two each retain one trimer, active also retains one CEBPZ.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs.contributions import l03_hsbp1 as hs
from runs.contributions.l02_nfyc import trimer
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CcaatOutput(Component):
    source = "Assume basal increment 0.1/T and 50% induced gain over HSBP1 model 1/T per site."
    primed: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    hsf: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    basal = parameter(0.1 / T, nonnegative=True)
    gain = parameter(0.5, nonnegative=True)
    _original = hs.parts[0].output * hsf / (1 * U + hsf)
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=_original * (primed + active) + (basal + gain * _original) * active,
                   publish_total=True)


free, primed, active = states = tuple(cell.stock(nucleus, key, U) for key in (
    "available_cebpz", "hspa1a_nfy", "hspa1a_nfy_cebpz",
))
parts: tuple[Component, ...] = (
    # As for SREBF2 use 1/(U T) association and 0.5/T release.
    CapPartner(cap=hs.locus, partner=trimer, occupied=primed, association=1 / (U * T)).named("hsp_nfy"),
    CapPartner(cap=primed, partner=free, occupied=active, association=1 / (U * T)).named("hsp_cbf"),
    Access(pool=primed).named("hsp_nfy_access"),
    CcaatOutput(primed=primed, active=active, hsf=hs.trimer, message=hs.message),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
