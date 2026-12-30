"""One optional pulse of receptor-clustered cytosolic cargo.

R03 CPX-356 Description and Complex properties (orthology inference).
Count active ATG12–ATG5 conjugates recruited with ATG16L1. Cytosolic
stocks index membrane faces and cumulative cargo crossing into lysosomes.
Keep this pulse distinct from the effective ferritin recovery pathway.
"""

from functools import partial

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l11_cog as g
from runs.contributions import l09_reformation as lys
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_vps4a import free, enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Lipidation(Component):
    source = (
        "PMC8064641, mammalian reconstitution with clustered ubiquitin model "
        "cargo on giant vesicles. Borrow cargo-dependent LC3 lipidation only. "
        "Initial ATG3-bound LC3 is precharged. ATG7 supplies new material. "
        "One unit each of charged LC3 and PE per cargo patch by normalization. "
        "Output carries LC3-PE. Resolve closure separately for generic "
        "clustered cargo only. Other clients lump this delay here. Unit input stocks give a characteristic time of 1 T."
    )
    catalyst: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    coupling = parameter(1 / (U * U * U * T), nonnegative=True)
    seal = cycle(
        rate=coupling * catalyst * cargo * charged * lipid,
        per_cycle=[spend(1, cargo), spend(1, charged), spend(1, lipid), form(1, closed), form(1, released)],
        publish_extent=True,
    )


class Closure(Component):
    source = (
        "R-HSA-5682388 and PMID 30030437, mammalian closure assay "
        "implicating CHMP2A and VPS4. Assume shared ESCRT-III patches "
        "are CHMP2A competent and shared VPS4A can reach the rim. "
        "Sequester one patch per lipidated carrier until scission. "
        "Borrow capture and ATP-dependent reset rates and one effective "
        "ATP charge from l11_vps4a. Rim-bound patches bypass endosomal reset."
    )
    rim: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    vps4: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    recruit = cycle(rate=assembly * rim * free,
                    per_cycle=[move(1, rim, bound), spend(1, free)])
    seal = cycle(rate=turnover * bound * vps4 * atp,
                 per_cycle=[move(1, bound, closed), form(1, free),
                            move(1, atp, adp), form(1, pi)], publish_extent=True)


class AutophagicDelivery(Component):
    source = (
        "Itakura et al. PMID 23217709, STX17 recruitment to completed "
        "autophagosomes and interaction with SNAP29 and VAMP8. Only closed "
        "carriers use route-specific SNARE sets. Borrow the illustrative "
        "Golgi pairing scale at 1 U free lysosomal capacity. One shared "
        "slot per delivery as in ferritin recovery. Count arrival before "
        "hydrolysis and return capacity only via l09_reformation."
    )
    closed: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pairing = parameter(2 / (U * U * T), nonnegative=True)
    fuse = cycle(
        rate=pairing * closed * ready * available,
        per_cycle=[spend(1, closed), spend(1, ready), spend(1, available),
                   form(1, delivered), form(1, cis), form(1, spent), form(1, outer)],
        publish_extent=True,
    )


# R-HSA-5678490. All cargo classes return the same E2 after transfer
# to PE. Free plus charged ATG3 changes only by free supply and loss.
atg3 = cell.stock(cytosol, "free_atg3", U)
Expansion = partial(Lipidation, released=atg3)
active = cell.stock(cytosol, "active_atg12_atg5_atg16l1", U)
cargo = cell.stock(cytosol, "clustered_autophagy_cargo", U)
charged = cell.stock(cytosol, "atg3_charged_lc3", U)
lipid = cell.stock(cytosol, "phagophore_pe", U)
rim = cell.stock(cytosol, "open_lc3_pe_carriers", U)
bound = cell.stock(cytosol, "escrt_iii_at_lc3_rim", U)
closed = cell.stock(cytosol, "closed_lc3_pe_carriers", U)
delivered = cell.stock(cytosol, "lysosome_delivered_cargo", U)
outer = cell.stock(cytosol, "accessible_fused_lc3_pe", U)
ready = cell.stock(cytosol, "autophagosome_ready_snares", U)
cis = cell.stock(cytosol, "autophagosome_cis_snares", U)
precursor = cell.stock(cytosol, "unconjugated_atg12", U)
supply = synthesis(precursor, 0.1 * U / T, source="Route the assumed supply through ATG7 before assembly.")
loss = degradation(active, 0.1 / T, source="Assume 10 T lifetime, slower than patch closure.")
expansion = Expansion(catalyst=active, cargo=cargo, charged=charged, lipid=lipid, closed=rim)
closure = Closure(rim=rim, free=free, bound=bound, closed=closed,
                  vps4=enzyme, atp=atp_c, adp=adp_c, pi=phosphate_c)
fusion = AutophagicDelivery(closed=closed, ready=ready, cis=cis, delivered=delivered, outer=outer,
                            available=lys.ready, spent=lys.spent)
access = Access(pool=lys.ready).named("lysosome_fusion_access")
reuse = g.SnareReuse(nsf=g.nsf, cis=cis, ready=ready, atp=atp_c, adp=adp_c).named("autophagy_nsf")
parts: tuple[Component, ...] = (
    supply, loss, expansion, closure, fusion, reuse, access,
    Access(pool=atg3).named("atg3_access"),
    # ESCRT-III closure here and the TBC1D15 bridge (l06_tbc1d15_lc3) both take open carriers.
    Access(pool=rim).named("open_lc3_pe_carrier_access"),
    synthesis(atg3, 0.1 * U / T, source="Assume the free ATG10 replacement flux."),
    degradation(atg3, 0.1 / T, source="Borrow ATG10 free lifetime, charged pool protected."),
)
# Synthetic one-patch supplies, no pulse by default and limited fusion sets.
start: dict[Stock, Quantity] = {
    atg3: 1 * U, precursor: 0 * U, active: 1 * U, cargo: 0 * U, charged: 1 * U, lipid: 1 * U,
    rim: 0 * U, bound: 0 * U, closed: 0 * U, outer: 0 * U, delivered: 0 * U, ready: 0.25 * U, cis: 0 * U,
}


# ATG3 (UniProt Q9NT62) supplies the cytosol pool read by Lipidation.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ATG3", atg3, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
