"""Conditional peroxisomal long-chain 4-hydroxyacyl-CoA pulse.
Q709F0. Follow Rashan et al. doi:10.1038/s41594-025-01596-4
(Fig. 1c two steps with a short CoA ester, Fig. 4 compartment
and chain preference). Extend the chemistry to long chains without
assigning a preferred length. Assume trans-2 output joins the common
ACOX1 enoyl cohort for chain-compatible pulses. This substrate loses phosphate after
ATP-dependent activation. Assume FAD internally recycled, no net
ETF reduction. Exclude the separate ordinary acyl-CoA assay of
PMID 21237683 from this compartment.

At equal pulse size, more ACAD11 initially draws more of LONP2's
ATP and supplies ADP for exchange. Track one acyl-CoA per state,
one transferred phosphate until elimination. Split an assumed 1/T
catalytic budget at unit stocks between the two domain activities.
No time mapping for the hepatocyte half-life in PMID 29449567.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_lonp2 import atp, adp
from runs.contributions.l05_catalase import enoyl, peroxisome
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HydroxyAcylProcessing(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    enoyl: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    kinase = parameter(0.5 / (U * U * T), nonnegative=True)
    elimination = parameter(0.5 / (U * T), nonnegative=True)
    activate = cycle(rate=kinase * enzyme * hydroxy * atp,
                     per_cycle=[move(1, hydroxy, intermediate), move(1, atp, adp)],
                     publish_extent=True)
    release = cycle(rate=elimination * enzyme * intermediate,
                    per_cycle=[move(1, intermediate, enoyl), form(1, pi)],
                    publish_extent=True)


active = cell.stock(peroxisome, "active_acad11", U)
hydroxy = cell.stock(peroxisome, "long_chain_4_hydroxyacyl_coa", U)
intermediate = cell.stock(peroxisome, "long_chain_4_phosphoacyl_coa", U)
pi = cell.stock(peroxisome, "phosphate", U)
reaction = HydroxyAcylProcessing(enzyme=active, hydroxy=hydroxy, intermediate=intermediate,
                                 enoyl=enoyl, atp=atp, adp=adp, pi=pi)
# ACAD11 forms a 4-chain enzyme. Mature ACAD11 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
acad11_assembly = homomer(
    "ACAD11", peroxisome, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=0.5 / (U * T),
    dissociation=0.1 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q709F0 (ACAD11), RHEA:17721, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    reaction, Access(pool=atp).named("peroxisomal_atp_access"),
    synthesis(acad11_assembly.chain, 0.1 * U / T, source="Assume balanced peroxisomal delivery at 1 U."),
    degradation(active, 0.1 / T, source="Borrow LONP2 illustrative lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, hydroxy: 0 * U, intermediate: 0 * U, pi: 0 * U,
}
parts = (*parts, *acad11_assembly.parts)
start.update(acad11_assembly.start)
