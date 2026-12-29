"""Positive FOXR1 response of the shared cytosolic HSPA6 pool.

Q6PIV2, PMID 34723967. Select the positive HSPA6 reporter and
transcript response in human cells despite repressor activity at
other genes. Treat one FOXR1-dependent site as an effective state.
Reporter activity alone does not establish direct binding in vivo.
Other factors including HSF1 are permissive. Keep their contribution
inside the existing optional HSPA6 supply.

Compare a 0.001 U responsive cohort with and without nuclear FOXR1,
at matched compatible clients. Follow message, ATP-dependent capture
and released clients. Count one FOXR1 and promoter in the responsive
state. Count held HSPA6 alongside free enzyme. Existing free loss
and supply remain the sole protein owners.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l02_hspa6 as h, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_znf410 import MotorDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class HspaOutput(MNTTemplate):
    source = "PMID 34723967. Borrow MNT background promoter weight with rapid export."


class HspaDelivery(MotorDelivery):
    source = "Lump translation and maturation. Assume 0.001 U midpoint and saturation balances 1 U free loss."


factor, site, bound = (cell.stock(nucleus, k, U) for k in ("free_foxr1", "hspa6_site", "hspa6_foxr1"))
message, inactive = (cell.stock(cytosol, k, U) for k in ("hspa6_induced_mrna", "hspa6_inactive"))
start: dict[Stock, Quantity] = {x: 0 * U for x in (factor, site, bound, message, inactive)}
parts: tuple[Component, ...] = (
    pt.synthesis(factor, 0 * U / T, source="Optional nuclear FOXR1 pulse."),
    pt.degradation(factor, 0.1 / T, source="Assume 10 T free lifetime."),
    RemodelerAccess(pool=factor).named("foxr1_access"),
    PromoterBinding(free=factor, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed).named("hspa6_foxr1_site"),
    HspaOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("hspa6_decay"),
    HspaDelivery(message=message, supply=h.supply.produce, maximum=0.1 * U / T),
)
