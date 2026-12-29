"""Conditional PTOV1–RBPJ recruitment at two existing promoter cohorts.

Q86YD1 GO:0005667 indicates a transcription regulator complex. The
direction here comes from human cell co-IP, promoter occupancy and reporter
experiments (PMC4021398, Fig. 3), where PTOV1 associated with RBP-Jk
under low Notch activity. Supply repression-competent RBPJ only in that
context. Omit other corepressors and do not equate degradation-eligible
NICD1 with active nuclear Notch.

Compare 0 and 1 U PTOV1 at fixed competent RBPJ. Assume a closed pool
of functional sets, exclusive occupancy with existing HES5 and NFI states,
and no initiation from PTOV1-occupied sites. Each occupied promoter
reserves both partners until release. No additional Pol II flow.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_hes5 as hes, l04_nfix as hey
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_zgpat import ZipCapture
from runs.nuclear_inventory import cell, nucleus


class RepressiveCapture(ZipCapture):
    source = "PMC4021398. Assume the ZIP capture scale and matched 2 T residence at both targets."


ptov1 = cell.stock(nucleus, "available_ptov1", U)
rbpj = cell.stock(nucleus, "repressive_rbpj", U)
hes_bound = cell.stock(nucleus, "hes1_ptov1_rbpj", U)
hey_bound = cell.stock(nucleus, "hey1_ptov1_rbpj", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ptov1, rbpj, hes_bound, hey_bound)}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=ptov1).named("ptov1_access"),
    RemodelerAccess(pool=rbpj).named("repressive_rbpj_access"),
    RemodelerAccess(pool=hes.empty).named("hes1_vacancy_access"),
    RepressiveCapture(
        factor=ptov1, partner=rbpj, available=hes.empty, occupied=hes_bound,
    ).named("ptov1_hes1"),
    RepressiveCapture(
        factor=ptov1, partner=rbpj, available=hey.vacant, occupied=hey_bound,
    ).named("ptov1_hey1"),
)
