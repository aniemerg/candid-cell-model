"""Q13085 RHEA:11308. PMID 29899443, human ACC1. Assume a basal
citrate-permissive active site following HLCS loading. Resolve
carboxybiotin formation before acetyl transfer. Count a site rather
than a filament. One bicarbonate carbon enters each bulk malonyl-
CoA, reappearing as CO2 on FASN extension. Buffer Mg and protons.

Compare FASN output and ACC2 loading at fixed biotin and increasing
apo-ACC1 delivery. Count one biotin on either loaded state and one
extra carbon in carboxybiotin. Retirement carries bound biotin out.
Primary hepatocyte totals 84600 copies/cell (PMID 35579278) still lack
an active fraction and a copies/U scale. The measured half-lives 41.9
and 47.6 h (PMID 29449567) now set protein loss, at the 10 min per T
mapping the rest of the cell uses, in place of the borrowed ACC2
residence.

R-HSA-75851 also lists MID1IP1 and THRSP as regulators of this step, and
the polymer level of control they act through was missing here. Both
partial reactions now carry a MIG12-dependent activation against the
cytosolic citrate pool l03_slc25a1 owns: Kim and colleagues 2010, PNAS
107(21):9626-31, PMID 20457939, measured more than 50-fold higher ACC
activity with recombinant MIG12 at 1 mM citrate and a citrate threshold
moved from above 5 mM into the range below 1 mM. Free MIG12 and the
Spot14 heterocomplex that sequesters it live in l10_mid1ip1, which owns
both regulators; this file only reads the free amount, so no allocation
is taken on it and the site counted here is still one site, now with a
stated polymer factor rather than a silent assumption. At zero free
MIG12 the factor is 1 and nothing about the earlier behavior changes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_acacb import donor, malonyl, atp_c, adp_c, phosphate_c, bicarbonate
from runs.contributions.l03_slc25a1 import citrate_c
from runs.contributions.l06_hlcs_acc2 import bound, ligase, amp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_mid1ip1 import mig12
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AccOne(Component):
    source = (
        "Borrow ACC2 biotin transfer and apparent ATP and acetyl midpoints "
        "(PMID 16854592, 100 micromolar/U), 1 U bicarbonate midpoint. "
        "Assume equally fast partial reactions giving saturated 1/T overall."
    )
    loaded: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    promoter: Stock = reads_amount(U)
    citrate: Stock = reads_amount(U)
    attach = parameter(0.1 / (U * T), nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    promoter_half = parameter(1 * U, within=(0.001, 1000))
    citrate_half = parameter(10 * U, within=(0.001, 1000))
    # Polymer activation, PMID 20457939: MIG12 binding raises ACC activity
    # more than 50-fold at 1 mM citrate and moves the citrate threshold from
    # above 5 mM into the physiological range below 1 mM. The 1 mM midpoint
    # is 10 U at the 100 micromolar/U scale used above; the 1 U MIG12
    # midpoint is assumed, no affinity being reported for the human pair.
    # With no free MIG12 the factor is 1 and the site behaves exactly as
    # before, which is the citrate-permissive single site this file assumed.
    _polymer = promoter / (promoter_half + promoter) * citrate / (citrate_half + citrate)
    _activation = 1 + 50 * _polymer
    mature = cycle(rate=attach * loaded * apo,
                   per_cycle=[move(1, loaded, ligase), move(1, apo, holo), form(1, amp)], publish_extent=True)
    fix = cycle(rate=turnover * _activation * holo * base / (1 * U + base) * atp / (1.2 * U + atp),
                per_cycle=[move(1, holo, charged), spend(1, base), move(1, atp, adp), form(1, pi)],
                publish_extent=True)
    transfer = cycle(rate=turnover * _activation * charged * acetyl / (0.58 * U + acetyl),
                     per_cycle=[move(1, charged, holo), move(1, acetyl, product)], publish_extent=True)


apo, active, charged = (
    cell.stock(cytosol, name, U) for name in ("apo_acc1", "active_acc1", "acc1_carboxybiotin")
)
# R-HSA-2993814 gives HLCS the metal-loaded enzyme ACACA:Mn2+, not bare
# apo-ACC1, and UniProt Q13085 annotates two manganese ions per subunit
# on the biotin carboxylase domain (inferred by similarity, not measured
# on the human protein). Declare that species here, with the rest of the
# ACC1 forms, and let l08_acaca_manganese own the loading and release
# that fill it from the shared cytosolic manganese pool.
metalled = cell.stock(cytosol, "acaca_mn2", U)
# Measured non-dividing primary human hepatocyte half-lives, two
# replicates, PMID 29449567 Data 2 row 42: ACACA 41.907 and 47.59 h,
# mean 44.7485 h, gene level. At 10 min per T this replaces the borrowed
# ACC2 residence used before; l08_acaca_manganese returns the bound
# cofactor at the same coefficient.
loss = 0.693147 / (44.7485 * 6 * T)
parts: tuple[Component, ...] = (
    AccOne(loaded=bound, ligase=ligase, amp=amp, apo=metalled, holo=active, charged=charged,
           atp=atp_c, adp=adp_c, pi=phosphate_c, base=bicarbonate, acetyl=donor, product=malonyl,
           promoter=mig12, citrate=citrate_c),
    Access(pool=bound).named("cytosolic_hlcs_biotinyl_amp_access"),
    Access(pool=apo).named("apo_acc1_access"),
    Access(pool=active).named("active_acc1_access"),
    # Spent by the HLCS transfer above and by metal release in
    # l08_acaca_manganese.
    Access(pool=metalled).named("acaca_mn2_access"),
    synthesis(apo, 0 * U / T, source="Optional cytosolic ACC1 input."),
    *(degradation(s, loss, source="Measured hepatocyte ACACA half-life, PMID 29449567 row 42.")
      for s in (apo, active)),
)
# The metal-loaded form is not retired here: it returns to apo through
# l08_acaca_manganese, which also returns the two ions carried out on
# retired holo enzyme. Carboxybiotin stays protected as before.
start: dict[Stock, Quantity] = {s: 0 * U for s in (apo, active, charged, metalled)}
