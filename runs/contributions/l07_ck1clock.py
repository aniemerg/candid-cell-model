"""Release the CRY-blocked SIRT1 promoter through PER and CK1delta.

R-HSA-9922273 and PMID 33443219 support PER-dependent recruitment
of CK1delta and phosphorylation-dependent displacement of CLOCK.
Resolve two candidate phosphates as suggested by Reactome, without
assigning residues. Select a competent subset of the existing CRY
and PER family pools with upstream priming implicit. Use the same
rapid nuclear access as l07_clock. The bulk PER repression law does
not count occupancy at this separate SIRT1 promoter.

Each displacement frees one promoter, CRY and PER. The kinase returns
after two ATP transfers. Keep the phosphorylated CLOCK and acetylated
BMAL1 together off DNA pending reset, so displacement cannot instantly
supply an active dimer. Include recruited and intermediate in promoter,
dimer, CRY, PER and kinase totals. Retain early dissociation before
the first transfer when ATP is scarce.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_clock import cry, per
from runs.contributions.l07_clockac import blocked, site
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Displacement(Component):
    source = (
        "R-HSA-9922273. Assume 1 T recruitment at unit partners, 2 T "
        "residence and unit-ATP 1/T per site as for l05_ubtf. Rapid "
        "nucleotide exchange. No kinase redundancy assumed."
    )
    blocked: Stock = reads_amount(U)
    per: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    cry: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=k * blocked * per * enzyme,
                    per_cycle=[spend(1, blocked), spend(1, per), spend(1, enzyme), form(1, recruited)])
    leave = cycle(rate=off * recruited,
                  per_cycle=[spend(1, recruited), form(1, blocked), form(1, per), form(1, enzyme)])
    first = cycle(rate=transfer * recruited * atp,
                  per_cycle=[move(1, recruited, intermediate), move(1, atp, adp)])
    displace = cycle(rate=transfer * intermediate * atp,
                     per_cycle=[move(1, intermediate, released), move(1, atp, adp), form(1, site),
                                form(1, cry), form(1, per), form(1, enzyme)], publish_extent=True)


kinase = cell.stock(nucleus, "active_csnk1d", U)
recruited = cell.stock(nucleus, "sirt1_clock_bmal1_cry_per_csnk1d", U)
intermediate = cell.stock(nucleus, "sirt1_clock_extra_p_cry_per_csnk1d", U)
released = cell.stock(nucleus, "displaced_clock_extra_2p_bmal1_ac", U)
parts: tuple[Component, ...] = (
    Displacement(blocked=blocked, per=per, enzyme=kinase, recruited=recruited,
                 intermediate=intermediate, site=site, cry=cry, released=released, atp=atp_c, adp=adp_c),
    *(RemodelerAccess(pool=s).named("ck1_access_" + s.key.replace(".", "_"))
      for s in (blocked, per, kinase, recruited)),
    synthesis(kinase, 0 * U / T, source="Conditional nuclear CK1delta pulse."),
    degradation(kinase, 0.1 / T, source="Assume free kinase lifetime 10 T like CDK4."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (kinase, recruited, intermediate, released)}
