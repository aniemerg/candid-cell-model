"""O95613 and Q2M2Z5. PCNT retention under a mitotic load pulse.

PMID 16980960 supports Kizuna-dependent integrity of pericentriolar
material and PLK1 phosphorylation. Use one accessible PCNT site per
local KIZ contact. Assume only a marked contact protects its site
against load-dependent displacement. The IPI record supports proximity,
not a measured affinity. Omit molecular force and spindle geometry.

Supply uncommitted PCNT sites without simultaneous interphase CEP131
delivery. At equal imposed load vary PLK1 and compare retained sites
available after release for reuse by the CEP290 pathway. Include both
contacts and displaced sites in PCNT totals. Both contacts hold KIZ.
Each protected site carries one phosphate until effective reset.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l01_gravin import free, atp_c, adp_c
from runs.contributions.l01_pcnt_cep131 import site
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PcmContact(TransContact):
    source = "Borrow PCNT 1/(U T) encounter and 2 T residence before strengthening."


class PcmRetention(Component):
    source = (
        "Assume one representative mark, 1/T maximal PLK1 turnover "
        "and 1 U ATP and contact midpoints, 4 T effective reset. "
        "Optional load is a loss hazard per T only on vulnerable sites."
    )
    kinase: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    lost: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    load = parameter(0 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    mark = cycle(rate=turnover * kinase * pair / (1 * U + pair) * atp / (1 * U + atp),
                 per_cycle=[move(1, pair, protected), move(1, atp, adp)])
    restore = cycle(rate=reset * protected, per_cycle=[move(1, protected, pair), form(1, pi)])
    detach = flow(source=available, target=lost, rate=load * available)
    separate = cycle(rate=load * pair, per_cycle=[move(1, pair, lost), form(1, factor)])


factor, pair, protected, lost = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_kizuna", "pcnt_kizuna", "pcnt_phospho_kizuna", "displaced_pcnt_sites",
))
parts: tuple[Component, ...] = (
    PcmContact(receptor=factor, sites=site, occupied=pair),
    PcmRetention(kinase=free, available=site, factor=factor, pair=pair, protected=protected,
                 lost=lost, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=site).named("core_pcnt_access"),
    Access(pool=pair).named("pcnt_kiz_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
