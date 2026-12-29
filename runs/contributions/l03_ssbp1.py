"""R-HSA-1592241. PMID 19951946 human NRF-2 responsive SSBP1
promoter. PMID 9033597 human mitochondrial SSB tetramer. Follow
a finite pulse after TOM presentation and count exposed binding
units without assigning a nucleotide footprint.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_p5cs as pam, translation as tr
from runs.contributions.l03_gabp import dimer
from runs.contributions.l03_mterf1 import TerminationExpression
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class SsbExpression(TerminationExpression):
    source = "Borrow MTERF1 promoter rates. One T for outer membrane delivery alone."


class MatrixCoating(Component):
    source = (
        "Lump assembly at 1 tetramer/T per 4 U available subunits. "
        "Borrow TFAM engagement and release rates for an independent "
        "pool of transiently exposed single-stranded sites."
    )
    single: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    covered: Stock = reads_amount(U)
    assembly = parameter(0.25 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    assemble = cycle(rate=assembly * single,
                     per_cycle=[spend(4, single), form(1, tetramer)], publish_extent=True)
    coat = cycle(rate=binding * tetramer * exposed,
                 per_cycle=[move(1, exposed, covered), spend(1, tetramer)])
    leave = cycle(rate=release * covered,
                  per_cycle=[move(1, covered, exposed), form(1, tetramer)])


locus = cell.stock(nucleus, "ssbp1_promoter", U)
bound = cell.stock(nucleus, "ssbp1_gabp", U)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "ssbp1_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
ims, inner, held, single, tetramer, exposed, covered = (
    cell.stock(matrix, name, U) for name in (
        "ims_pre_ssbp1", "timm23_pam_ssbp1", "hspa9_adp_ssbp1", "ssbp1_monomer",
        "free_ssbp1_tetramer", "exposed_mtssb_sites", "covered_mtssb_sites",
    )
)
# Same effective HSPA9 import and processing as P5CS. Each new
# tetramer requires four motor cycles competing with ATP5B.
parts: tuple[Component, ...] = (
    SsbExpression(factor=dimer, locus=locus, bound=bound, message=message,
                  precursor=precursor, active=ims),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_ssbp1"),
    tr.MessageDecay(message=message, inactive=inactive).named("ssbp1_decay"),
    pam.PamEntry(precursor=ims, free=pam.slots, held=inner).named("ssbp1_pam_entry"),
    pam.MatrixMotor(held=inner, free=pam.slots, motor=pam.motor, complexed=held,
                    imported=single, atp=pam.atp_m, adp=pam.adp_m, pi=pam.phosphate).named("ssbp1_import"),
    MatrixCoating(single=single, tetramer=tetramer, exposed=exposed, covered=covered),
    Access(pool=tetramer).named("ssbp1_access"),
    degradation(tetramer, 0.05 / T, source="Assume 20 T free lifetime and protection on DNA."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (locus, bound, message, inactive, engaged, precursor, ims,
                       inner, held, single, tetramer, exposed, covered)
}
