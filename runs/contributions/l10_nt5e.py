"""Extracellular nucleotide competition upstream of ADA2 and ENT1.

Compare adenosine supply and inosine import at equal AMP with or
without external dTMP. Each turnover releases one outside phosphate
and one corresponding nucleoside. No access to intracellular AMP or
dTMP. Assume buffered water and permissive metal loading.
MAR04179. ENTPD8 supplies external CMP, which competes for the same
sites. Count three external Pi for each CTP fully converted through
CDP and CMP to free cytidine before any import.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l09_ada2 import adenosine, outside as inosine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EctoNucleotidase(Component):
    source = (
        "P21589 RHEA:11080. Borrow dTMP Km 8 micromolar from soluble "
        "human CD73 (PMID 22997138) and AMP Km 10.5 micromolar "
        "(PMID 34403084) for sites on GPI-linked dimers. Separate "
        "assays, assume competitive occupancy and 1/T AMP maximal "
        "turnover per site as in l09_ada2. Use the same bath 1 mM/U."
    )
    enzyme: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    dtmp: Stock = reads_amount(U)
    imp: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    cytidine: Stock = reads_amount(U)
    ino: Stock = reads_amount(U)
    flavin: Stock = reads_amount(U)
    mononucleotide: Stock = reads_amount(U)
    ado: Stock = reads_amount(U)
    dt: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _a = amp / (0.0105 * U)
    _t = dtmp / (0.008 * U)
    # Human CD73, "Substrate binding modes of purine and pyrimidine
    # nucleotides" Table S1. Use IMP 39 relative to AMP 100 as an
    # activity proxy at the same assumed midpoint, not a kcat fit.
    _i = imp / (0.0105 * U)
    # PMC9694112 Table 1 human soluble CD73 FAD Km 18.4 µM.
    # Use the RFVT2 1 µM/U flavin convention. Borrow the ratio
    # of FAD and AMP Vmax (12.3 and 188 nmol/min/mg protein).
    # Resolve AMP release before the rapid second cut.
    _f = flavin / (18.4 * U)
    # RHEA:29368. PMC8677862 measured human CD73 activity at 1 mM
    # CMP. Assume AMP midpoint and half AMP maximum pending matched
    # saturation curves. Use the same study's relative dTMP activity.
    _c = cmp / (0.0105 * U)
    _rate = turnover * enzyme / (1 + _a + _t + _i + _f + _c)
    release_cytidine = cycle(rate=0.5 * _rate * _c,
                             per_cycle=[move(1, cmp, cytidine), form(1, pi)], publish_extent=True)
    split_fad = cycle(rate=(12.3 / 188) * _rate * _f,
                      per_cycle=[move(1, flavin, mononucleotide), form(1, amp)], publish_extent=True)
    release_inosine = cycle(rate=0.39 * _rate * _i,
                             per_cycle=[move(1, imp, ino), form(1, pi)], publish_extent=True)
    purine = cycle(rate=_rate * _a, per_cycle=[move(1, amp, ado), form(1, pi)], publish_extent=True)
    pyrimidine = cycle(rate=0.494 * _rate * _t, per_cycle=[move(1, dtmp, dt), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "surface_nt5e_sites", U)
amp = cell.stock(cytosol, "amp_outside", U)
dtmp = cell.stock(cytosol, "dtmp_outside", U)
dt = cell.stock(cytosol, "thymidine_outside", U)
imp = cell.stock(cytosol, "imp_outside", U)
cmp = cell.stock(cytosol, "cmp_outside", U)
cytidine = cell.stock(cytosol, "cytidine_outside", U)
fad = cell.stock(cytosol, "fad_outside", U)
fmn = cell.stock(cytosol, "fmn_outside", U)
reaction = EctoNucleotidase(enzyme=active, amp=amp, dtmp=dtmp, ado=adenosine, dt=dt, pi=phosphate,
                            cmp=cmp, cytidine=cytidine,
                            flavin=fad, mononucleotide=fmn,
                            imp=imp, ino=inosine)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.001 * U / T, source="Assume surface delivery sustaining 0.01 U sites."),
    degradation(active, 0.1 / T, source="Assume 10 T surface lifetime including shedding."),
)
start: dict[Stock, Quantity] = {active: 0.01 * U, amp: 0 * U, dtmp: 0 * U, dt: 0 * U, imp: 0 * U}
start.update({fad: 0 * U, fmn: 0 * U, cmp: 0 * U, cytidine: 0 * U})
