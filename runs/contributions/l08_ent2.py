"""Q14542 RHEA:75375. Human ENT2 in PK15 cells, PMID 10722669.
Inosine Km 50 micromolar = 0.05 U using ADA2's assumed 1 mM/U bath.
Compare PNP phosphorolysis after a small extracellular inosine pulse
with versus without ENT2 alongside ENT1. Each transfer conserves the
sum of inside and outside inosine. Reverse the pulse to see competition
with PNP for cytosolic inosine. MAR04985 adds ENBT1's guanine
pool on each side. Compare HPRT1 salvage at fixed outside guanine
while changing inosine. Count each purine independently.

MAR04847. Include free adenine from MTAP. PMC3173155 compares
human ENT2 nucleobase uptake in oocytes. Assume the same 1 mM
proxy as guanine and the ENT2 concentration scale on both sides.
APRT uses a different effective local scale. Compare AMP salvage
and extracellular adenine at fixed MTAP as ENT2 varies. Sum both
free pools plus adenine captured in AMP.

MAR04848. Use the same nucleobase proxy for hypoxanthine
(PMC3173155). Compare SLC23A3 sodium demand and XDH access
at fixed external pulse with varying inosine. Each ENT2 trip
retains the purine without moving sodium.

MAR04882. Include uracil (PMID 12006583) using the common
1 mM nucleobase midpoint. Compare UPP1 salvage and DPYD reduction
after an outer uracil pulse with changing hypoxanthine. Track the
pyrimidine independently of purines across both compartments.

MAR04980. Apply the common nucleobase estimate to thymine
(PMC3173155). Compare DPYD dihydrouracil output with and without
TYMP-derived thymine. Include external thymine when accounting for
thymidine cleavage and dihydrothymine formation.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_tymp import base as thymine
from runs.contributions.l01_upp2 import uracil
from runs.contributions.l08_enbt1 import guanine, outside as guanine_out
from runs.contributions.l09_ada2 import inside, outside, base
from runs.contributions.l08_slc23a3 import outside as hyp_out
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_mtap import adenine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ent2(Component):
    source = (
        "Assume equal volumes, symmetric saturation, shared occupancy.  "
        "Choose 0.05/T so 1 U ENT2 matches the dilute 1/T ENT1 hazard, "
        "filling remaining bath access at unit carriers. Inside access "
        "also includes PNP. Allocation can skew net exchange under demand."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    to: Stock = reads_amount(U)
    ti: Stock = reads_amount(U)
    uo: Stock = reads_amount(U)
    ui: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    go: Stock = reads_amount(U)
    gi: Stock = reads_amount(U)
    # PMID 12006583 ENT2 oocyte nucleobase transport, reported 0.7-2.6
    # mM range across substrates. Assume 1 mM for guanine at 1 mM/U.
    kg = parameter(1 * U, within=(0.001, 1000))
    km = parameter(0.05 * U, within=(0.001, 1000))
    turnover = parameter(0.05 / T, nonnegative=True)
    _bases = go + gi + ao + ai + ho + hi + uo + ui + to + ti
    _available = turnover * carrier / (1 + (bath + cyt) / km + _bases / kg)
    hazard = _available / km
    thymine_in = flow(source=to, target=ti, rate=_available * to / kg, publish_total=True)
    thymine_out = flow(source=ti, target=to, rate=_available * ti / kg, publish_total=True)
    uracil_in = flow(source=uo, target=ui, rate=_available * uo / kg, publish_total=True)
    uracil_out = flow(source=ui, target=uo, rate=_available * ui / kg, publish_total=True)
    hyp_in = flow(source=ho, target=hi, rate=_available * ho / kg, publish_total=True)
    hyp_out = flow(source=hi, target=ho, rate=_available * hi / kg, publish_total=True)
    recover = flow(source=ao, target=ai, rate=_available * ao / kg, publish_total=True)
    release = flow(source=ai, target=ao, rate=_available * ai / kg, publish_total=True)
    take_base = flow(source=go, target=gi, rate=_available * go / kg, publish_total=True)
    give_base = flow(source=gi, target=go, rate=_available * gi / kg, publish_total=True)
    enter = flow(source=bath, target=cyt, rate=hazard * bath, publish_total=True)
    leave = flow(source=cyt, target=bath, rate=hazard * cyt, publish_total=True)


carrier = cell.stock(cytosol, "surface_ent2", U)
adenine_out = cell.stock(cytosol, "external_adenine", U)
uracil_out = cell.stock(cytosol, "external_uracil", U)
thymine_out = cell.stock(cytosol, "external_thymine", U)
transport = Ent2(carrier=carrier, bath=outside, cyt=inside, go=guanine_out, gi=guanine,
                 ai=adenine, ao=adenine_out, hi=base, ho=hyp_out,
                 ui=uracil, uo=uracil_out, ti=thymine, to=thymine_out)
supply = synthesis(carrier, 0 * U / T, source="Optional pulse independent of ENT1.")
loss = degradation(carrier, 0.05 / T, source="Borrow ENT1 lifetime of 20 T.")
parts: tuple[Component, ...] = (
    Access(pool=hyp_out).named("external_hypoxanthine_access"),
    Access(pool=guanine_out).named("external_guanine_access"),
    transport, supply, loss, Access(pool=outside).named("external_inosine_access"),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, adenine_out: 0 * U, uracil_out: 0 * U, thymine_out: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=adenine_out).named("bl_l08_ent2_adenine_out_access"),
    SharedDemand(pool=carrier).named("bl_l08_ent2_carrier_access"),
)
