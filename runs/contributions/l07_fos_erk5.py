"""ERK5 protects nascent FOS from cytoplasmic UBR1 before import.

OPM-Q13164-P01100. PMID 17018293 distinguishes S32-dependent loss of
UBR1 interaction from T232-dependent export inhibition. Select only
the former during first entry. Assume complete exclusion at S32P.
Borrow UBR1's USE1 donor route and four-Ub commitment proxy without
assigning an N-degron. No second E3 or proteasome. Track the marked
AP-1 cohort separately through CCND1 before export or SUMO editing.
Assume no direct S32 effect on dimerization, DNA binding or output.

At fixed FOS translation and UBR1 compare active ERK5 inputs for
competition with arginylated clients and for CCND1 RNA. Include
one FOS in each UBR1 intermediate, proteasome and peptide equivalent.
Only the competing kinase branch costs ATP here. Count one retained
phosphate per protected chain until it leaves with free protein loss.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_fos_sumo as f, l09_ubr1 as ub
from runs.contributions.l05_mitf_gsk import MitfKinase, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class FosShield(MitfKinase):
    source = "PMID 17018293. Borrow ERK2-MITF transfer rate of 1/(U² T)."


class FosRecognition(ub.ArgRecognition):
    source = "Assume UBR1 encounter 1/(U T), escape 0.5/T and commitment 1/T as for ATE1 cargo."


kinase, protected, tagged, busy, products = (
    cell.stock(cytosol, key, U) for key in (
        "active_erk5", "s32p_fos", "ubr1_tagged_fos", "proteasome_fos", "ubr1_fos_peptides",
    )
)
chain = tuple(cell.stock(cytosol, f"ubr1_fos_ub_{i}", U) for i in range(5))
free, pair, occupied = (
    cell.stock(nucleus, key, U) for key in ("s32p_fos", "s32p_fos_jun", "ccnd1_h3ac_ctnnb1_s32p_fos_jun")
)
parts: tuple[Component, ...] = (
    synthesis(kinase, 0 * U / T, source="Optional cytosolic active MAPK7 pulse."),
    degradation(kinase, 0.1 / T, source="Borrow free nuclear kinase 10 T lifetime."),
    FosShield(enzyme=kinase, before=f.fos.protein, after=protected, atp=atp_c, adp=adp_c),
    FosRecognition(ligase=ub.active, client=f.fos.protein, bound=chain[0], finished=chain[-1], tagged=tagged),
    *(ub.Use1Transfer(client=chain[i], product=chain[i+1], donor=ub.charged,
                      empty=ub.use1).named(f"fos_ubr1_transfer_{i}") for i in range(4)),
    ub.Delivery(extracted=tagged, available=ub.free, occupied=busy).named("deliver_ubr1_fos"),
    ub.Process(bound=busy, free=ub.free, products=products).named("process_ubr1_fos"),
    f.FosEntry(incoming=protected, free=free).named("s32p_fos_entry"),
    degradation(free, 0.25 / T, source="Match unmarked nuclear FOS lifetime of 4 T."),
    f.NucleosomeContact(reader=f.jun, free=free, bound=pair).named("s32p_fos_jun"),
    f.NucleosomeContact(reader=pair, free=f.template, bound=occupied).named("ccnd1_s32p_ap1"),
    f.FosCompletion(productive=ac.productive, actb=f.tx.actb_available, aldh2=f.tx.aldh2_available,
                    available=occupied, message=f.cc.incoming).named("ccnd1_s32p_fos"),
    *(f.RemodelerAccess(pool=s).named(f"erk5_fos_access_{i}")
      for i, s in enumerate((f.fos.protein, chain[0], free, pair))),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (kinase, protected, tagged, busy, products, *chain, free, pair, occupied)
}
