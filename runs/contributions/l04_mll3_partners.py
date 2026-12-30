"""PTIP:PAGR1, NCOA6 and KDM6A complete the MLL3 and MLL4 complexes and erase K27.

Reactome R-HSA-9821412 and R-HSA-9821410 (release 99, nucleoplasm):
the PAXIP1:PAGR1 complex, NCOA6 and KDM6A bind the MLL3 complex and
the MLL4 complex, whose other members are the WRAD subunits WDR5,
RBBP5, ASH2L and DPY30. Both paralogs are kept in this one file
because the measurement below is a single association covering them
both, so they share every class and partner here. Measured context:
- Cho et al. 2007 (J Biol Chem 282:20395, PMID 17500065): PTIP
  (PAXIP1) associates with the MLL3- and MLL4-containing histone H3
  lysine 4 methyltransferase complex, one association reported for
  the two paralogs together.
- Patel et al. 2007 (Dev Cell 13:580, PMID 17925232): the
  BRCT-domain protein PTIP links PAX2 to an H3K4 methyltransferase
  complex.
- van Nuland et al. 2013 (Mol Cell Biol 33:2067, PMID 23508102):
  label-free quantitative mass spectrometry of the human SET1/MLL
  complexes gave their subunit composition and stoichiometry, with
  interactors distributed over the different complexes. No numeric
  ratio is in the abstract, so only the single-copy reading is taken.
None of these gives a rate or an affinity.

Free KDM6A comes from runs.methylation. The unbound enzyme can
erase the pooled K27 signal. Loading it onto KMT2C or KMT2D removes
that same unit from free catalysis and free loss. Release restores
it. Count one KDM6A per completed assembly in the total inventory.

The two WRAD-bound complexes compete for a PAXIP1:PAGR1 dimer,
NCOA6 and KDM6A. Each capture also removes the assembly from its
existing H3K4 role until release. The bound enzyme can convert the
terminal K27 mark to me2 and then me1. Each transfer uses the
l07_jmjd3 oxidation law and shared 2-oxoglutarate and oxygen, with
one succinate, CO2 and formaldehyde per event. These rates are
borrowed from KDM6B. The free enzyme retains its coarser net loss.
No enhancer-specific targeting or net change in mark level is assumed.

Use a single concerted loading step and assume a 2 T residence.
The prior separate KDM6A input of 0.05 U/T and 0.25/T loss implied
0.2 U in isolation. The existing free pool has a 1 U reference.
Scale the illustrative coefficient to 0.2/(U³ T) to preserve the
loading request at those reference amounts. Early availability and
the subsequent competition change. The dimer and NCOA6 retain their
own synthesis and loss. All protected residence is assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions import l03_bbox1 as carbon
from runs.contributions.l07_aebp2 import me1, me2
from runs.contributions.l07_jmjd3 import Jmjd3Loss
from runs.contributions.l07_kmt2c import active as assembly
from runs.contributions.l07_kmt2d import active as assembly_d
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_maoa import oxygen
from runs.methylation import kdm6a
from runs.nuclear_inventory import cell, marked, nucleus


class PartnerLoading(Component):
    source = (
        "R-HSA-9821412; PMIDs 17500065 and 23508102 for the roster and "
        "a single copy of each partner. Assume one concerted 0.2/(U³ T) "
        "loading of the PAXIP1:PAGR1 dimer, NCOA6 and KDM6A onto the "
        "assembled MLL3:WRAD, with 2 T residence. The order of binding "
        "is unresolved and absorbed here. No rate is measured."
    )
    assembly: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    ncoa6: Stock = reads_amount(U)
    kdm6a: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    loading = parameter(0.2 / (U * U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    load = cycle(
        rate=loading * assembly * dimer * ncoa6 * kdm6a,
        per_cycle=[spend(1, assembly), spend(1, dimer), spend(1, ncoa6), spend(1, kdm6a),
                   form(1, complete)],
    )
    unload = cycle(
        rate=release * complete,
        per_cycle=[spend(1, complete), form(1, assembly), form(1, dimer), form(1, ncoa6),
                   form(1, kdm6a)],
    )


class Kdm6aLoss(Jmjd3Loss):
    source = (
        "R-HSA-9821412 places KDM6A in this complex, and l07_jmjd3 and "
        "l07_uty both leave it out as lumped. Reuse the KDM6B kinetics "
        "of l07_jmjd3 unchanged: 0.3/T with the Km ratio and 1 U "
        "cosubstrate midpoints. Those are family values, not a KDM6A "
        "measurement, and l07_uty notes KDM6A recognises K27 more "
        "strongly than UTY, so this is a conservative reading."
    )


dimer, ncoa6, complete = states = tuple(cell.stock(nucleus, key, U) for key in (
    "paxip1_pagr1", "free_ncoa6", "assembled_kmt2c_wrad_ptip_ncoa6_kdm6a",
))
complete_d = cell.stock(nucleus, "assembled_kmt2d_wrad_ptip_ncoa6_kdm6a", U)
released = cell.stock(nucleus, "kdm6a_formaldehyde", U)
# The two assemblies keep their one policy each in l07_kmt2c and
# l07_kmt2d, the terminal K27 mark and K27me2 theirs in l07_uty, and
# 2-oxoglutarate and O2 theirs in l01_nit2 and l10_jmjd4. Loading on
# both arms and loss draw each of the three partner pools, so their
# policies are owned here. Each completed complex is retained by
# demethylation, so only unloading draws it.
parts: tuple[Component, ...] = (
    pt.synthesis(dimer, 0.05 * U / T, source=(
        "Assume supply balancing loss at 1 U of PAXIP1:PAGR1, taken as one "
        "unit. Pairing of the two chains is not resolved separately.")),
    pt.degradation(dimer, 0.05 / T, source="Borrow the 20 T free nuclear factor lifetime. Bound dimer is exempt."),
    pt.synthesis(ncoa6, 0.05 * U / T, source="Assume supply balancing loss at 1 U free NCOA6."),
    pt.degradation(ncoa6, 0.05 / T, source="Borrow the same 20 T lifetime. Bound NCOA6 is exempt."),
    PartnerLoading(assembly=assembly, dimer=dimer, ncoa6=ncoa6, kdm6a=kdm6a,
                   complete=complete).named("l04_mll3_partner_loading"),
    Kdm6aLoss(enzyme=complete, tri=marked, di=me2, mono=me1, oxygen=oxygen, keto=carbon.keto,
              succinate=carbon.succinate, gas=carbon.gas,
              released=released).named("l04_mll3_kdm6a_k27_loss"),
    # The MLL4 arm. PMID 17500065 reports one association for MLL3 and
    # MLL4, so the same classes and rates with the KMT2D assembly.
    PartnerLoading(assembly=assembly_d, dimer=dimer, ncoa6=ncoa6, kdm6a=kdm6a,
                   complete=complete_d).named("l04_mll4_partner_loading"),
    Kdm6aLoss(enzyme=complete_d, tri=marked, di=me2, mono=me1, oxygen=oxygen, keto=carbon.keto,
              succinate=carbon.succinate, gas=carbon.gas,
              released=released).named("l04_mll4_kdm6a_k27_loss"),
    RemodelerAccess(pool=dimer).named("l04_paxip1_pagr1_access"),
    RemodelerAccess(pool=ncoa6).named("l04_free_ncoa6_access"),
    RemodelerAccess(pool=kdm6a).named("l04_free_kdm6a_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, complete_d, released)}
