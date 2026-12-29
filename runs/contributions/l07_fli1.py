"""Endothelin-responsive FLI1 occupancy on a dermal COL1A2 pulse.

PMID 24708674 reports endothelin-dependent PKCδ activation and
FLI1 T312 marking in normal dermal fibroblasts. Begin at the shared
nuclear kinase, leaving the receptor and c-Abl relay upstream.
PMIDs 19158279 and 17884818 support direct T312 transfer followed
by PCAF-dependent K380 acetylation and reduced promoter occupancy
in a TGF-beta context. Test that release mechanism conditionally
here. Use the KAT2B activity of assembled PCAF as a proxy without
requiring SAGA membership. Assume release on acetylation and no
return of modified FLI1 before turnover.

Compare equal FLI1 and nuclear PKCδ at low and high acetyl-CoA
with 0.001 U promoter. Follow the common mature COL1A2 transcript
after rapid processing, bypassing the optional osteoblast tail
extension. Supply COL1A1 separately. Two alpha1 and one alpha2
chains enter each set. Each release spends one acetyl donor after
one ATP transfer. Count the promoter once in each occupied state,
and retain both marks on released protein until loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_hur_prkcd import active
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_tent5a import second
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, atp_c, adp_c
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_pcaf import pcaf
from runs.contributions.l07_saga import acetyl_coa, coa
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Fli1Priming(CadherinTailTransfer):
    source = "PMID 19158279. Assume 1/(U T) kinase transfer with 1 U ATP midpoint."


class Fli1Departure(Component):
    source = "PMID 17884818. Borrow KAT2B 0.3/(U² T) scale and assume immediate release."
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    k = parameter(0.3 / (U * U * T), nonnegative=True)
    modify = cycle(rate=k * enzyme * marked * donor,
                   per_cycle=[move(1, marked, released), form(1, vacant), move(1, donor, spent)],
                   publish_extent=True)


free, site, bound, primed, released = (
    cell.stock(nucleus, label, U) for label in
    ("free_fli1", "col1a2_promoter", "col1a2_fli1", "col1a2_fli1_pt312", "fli1_pt312_k380ac")
)
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U / T, source="Optional dermal nuclear FLI1 pulse."),
    *(degradation(s, 0.1 / T, source="Assume free 10 T lifetime.") for s in (free, released)),
    RemodelerAccess(pool=free).named("fli1_access"),
    RemodelerAccess(pool=bound).named("fli1_bound_access"),
    NucleosomeContact(reader=free, free=site, bound=bound).named("fli1_col1a2"),
    Fli1Priming(kinase=active, before=bound, after=primed, atp=atp_c, adp=adp_c),
    Fli1Departure(enzyme=pcaf, marked=primed, vacant=site, released=released, donor=acetyl_coa, spent=coa),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=site, message=second[1]).named("col1a2_derepressed"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, site, bound, primed, released)}
