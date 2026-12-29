"""WNK4 Q96J92 RHEA:46608. PMID 26422504 kinase assays and
mammalian cells support chloride inhibition of WNK4 signaling. PMID
18270262 identifies three SPAK sites on human NCC, Thr46/55/60.
Assume these form a fully activated cohort. Each SPAK priming costs
one ATP and each NCC activation three, with Mg and H buffered.

OPM-Q96J92-Q9UEW8. PMID 16990453 and PMC8115323 support
WNK-dependent T-loop activation. Resolve SPAK CCT docking before
direct transfer to Thr233. Leave S-motif marks unresolved.
One docked pair counts toward both totals and temporarily excludes
KLHL3 and WNK3. Compare KLHL3 capture with changing resting SPAK.

Compare NCC uptake at fixed resting SPAK and NCC with a WNK4 pulse
and without it. Inward NCC flux raises chloride, suppressing further
priming, and provides pump substrate. Existing WNK3 shares both SPAK
states. Count retired active proteins in the phosphate balance.

OPM-Q96J92-O95747. PMID 16083423 supports direct OXSR1
activation by WNK4. Resolve only the effective Thr185 mark
already counted in l05_wnk1. Use that module's 1/T priming,
0.684 U recruitment and 0.52 U ATP scales from WNK1 as proxies
for OXSR1. Choose dissociation/docking = 0.684 U and assume
equal docking constants of SPAK and OXSR1. At fixed
WNK4 and resting SPAK compare priming and sequential NCC marking
through l05_oxsr1 as resting OXSR1 varies. One transferred phosphate
per kinase, no second OXSR1 activation state.
"""
from runs.contributions import l05_wnk1 as osr
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, spend, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l08_wnk3 import idle, kinase
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_ncc import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChlorideFeedback(Component):
    source = (
        "Assume rapid inhibitory occupancy at 1 U cytosolic chloride "
        "and negligible ligand depletion. Borrow WNK3 NCC marking "
        "scales. Assume 1/(U T) docking, 0.5/T dissociation and "
        "1/(U T) transfer from chloride-permissive complexes. "
        "Allow competition between dissociation and priming at 2/T. "
        "Lump successive NCC marks at a third of the single "
        "transfer rate. Short pulse before phosphatase recovery."
    )
    wnk: Stock = reads_amount(U)
    chloride: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    spak: Stock = reads_amount(U)
    osr_pair: Stock = reads_amount(U)
    osr_idle: Stock = reads_amount(U)
    osr_active: Stock = reads_amount(U)
    dormant: Stock = reads_amount(U)
    ncc: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    inhibition = parameter(1 * U, within=(0.001, 1000))
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    priming = parameter(1 / (U * T), nonnegative=True)
    marking = parameter((1 / 3) / (U * U * T), nonnegative=True)
    osr_escape = parameter(0.684 / T, nonnegative=True)
    osr_turn = parameter(1 / T, nonnegative=True)
    dock_osr = cycle(
        rate=binding * wnk * osr_idle,
        per_cycle=[spend(1, wnk), spend(1, osr_idle), form(1, osr_pair)], publish_extent=True,
    )
    detach_osr = cycle(
        rate=osr_escape * osr_pair,
        per_cycle=[spend(1, osr_pair), form(1, wnk), form(1, osr_idle)],
    )
    prime_osr = cycle(
        rate=osr_turn * osr_pair * inhibition / (inhibition + chloride) * atp / (0.52 * U + atp),
        per_cycle=[move(1, osr_pair, osr_active), form(1, wnk), move(1, atp, adp)],
        publish_extent=True,
    )
    dock = cycle(rate=binding * wnk * resting,
                 per_cycle=[spend(1, wnk), spend(1, resting), form(1, pair)], publish_extent=True)
    detach = cycle(rate=escape * pair,
                   per_cycle=[spend(1, pair), form(1, wnk), form(1, resting)])
    _available = pair * inhibition / (inhibition + chloride)
    prime = cycle(rate=priming * _available * atp,
                  per_cycle=[move(1, pair, spak), form(1, wnk), move(1, atp, adp)], publish_extent=True)
    activate = cycle(rate=marking * spak * dormant * atp,
                     per_cycle=[move(1, dormant, ncc), move(3, atp, adp)], publish_extent=True)


wnk = cell.stock(cytosol, "competent_wnk4", U)
dormant = cell.stock(cytosol, "unmarked_apical_slc12a3", U)
osr_pair = cell.stock(cytosol, "wnk4_oxsr1_complex", U)
docked = cell.stock(cytosol, "wnk4_spak_complex", U)
route = ChlorideFeedback(wnk=wnk, pair=docked, chloride=chloride_in, resting=idle, spak=kinase,
                         osr_pair=osr_pair, osr_idle=osr.idle, osr_active=osr.kinase,
                         dormant=dormant, ncc=active, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    Access(pool=osr_pair).named("wnk4_oxsr1_fates"),
    route, Access(pool=docked).named("wnk4_spak_fates"),
    Access(pool=dormant).named("unmarked_ncc_access"),
    *(synthesis(p, 0 * U / T, source="Optional distal tubule pulse.") for p in (wnk, dormant)),
    *(degradation(p, 0.05 / T, source="Borrow NCC 20 T lifetime.") for p in (wnk, dormant)),
)
start: dict[Stock, Quantity] = {osr_pair: 0 * U, docked: 0 * U, wnk: 0 * U, dormant: 0 * U}
