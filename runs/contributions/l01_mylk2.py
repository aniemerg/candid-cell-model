"""Fast skeletal light-chain phosphorylation competes for repaired CaM.

At fixed MSRA product and calcium compare mobile calcium and CAPN3
release with or without skeletal kinase. Count one CaM and four Ca
per active kinase. One ATP becomes ADP per marked MYLPF equivalent.
Keep this muscle pulse distinct from smooth muscle and cardiac sites.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l02_msra import repaired
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SkeletalActivation(Component):
    source = (
        "Q9H1R3 RHEA:22004. PMID 16299103 supports calcium/calmodulin "
        "dependence in fast mouse muscle. Borrow the l02_akap5 four-Ca "
        "loading approximation for a traceable repaired CaM cohort only. "
        "Assume effective 1 T encounters at unit inputs, 2 T active "
        "residence, 2/T free partner access, buffered Mg and protons. "
        "Restrict to early phosphorylation before phosphatase return."
    )
    kinase: Stock = reads_amount(U)
    cam: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    light: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    cam_access = share(cam, capacity=ceiling * cam, grant=proportional)
    kinase_access = share(kinase, capacity=ceiling * kinase, grant=proportional)
    association = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * kinase * cam * ca,
                 per_cycle=[move(1, kinase, active), spend(1, cam), spend(4, ca)])
    reset = cycle(rate=off * active,
                  per_cycle=[move(1, active, kinase), form(1, cam), form(4, ca)])
    mark = cycle(rate=activity * active * light * atp,
                 per_cycle=[move(1, light, marked), move(1, atp, adp)], publish_extent=True)


kinase = cell.stock(cytosol, "available_mylk2", U)
active = cell.stock(cytosol, "mylk2_cam_ca4", U)
light = cell.stock(cytosol, "mylpf_sites", U)
marked = cell.stock(cytosol, "phospho_mylpf_sites", U)
route = SkeletalActivation(kinase=kinase, cam=repaired, ca=calcium, active=active,
                           light=light, marked=marked, atp=atp_c, adp=adp_c).named("mylk2_skeletalactivation")
parts: tuple[Component, ...] = (
    route,
    synthesis(kinase, 0 * U / T, source="Optional fast skeletal muscle cohort."),
    degradation(kinase, 0.05 / T, source="Assume 20 T lifetime for free MYLK2."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (kinase, active, light, marked)}
