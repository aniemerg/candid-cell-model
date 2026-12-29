"""Importin alpha/beta carries released NICD1 into the nucleus.

Reactome R-HSA-157926 (release 99): NICD1 traffics to the nucleus.
Struhl and Adachi 1998 (Cell 93:649, PMID 9604939), Drosophila in
vivo: the released Notch intracellular domain reaches the nucleus
and acts there. Huenniger et al. 2010 (Cell Mol Life Sci 67:3187,
PMID 20454918), human cell lines: NICD import uses the canonical
importin alpha/beta1 route. NICD bound importins alpha3, alpha4 and
alpha7 but not alpha1 or alpha5 in pull-downs, and knockdown of
alpha3 or alpha4 (alpha7 less) lowered nuclear import and Notch
signalling. No rate or affinity is given in the abstract.

Already present. l09_aph1a lumps nuclear entry with degron licensing
in one 1 T delay and l05_notch3 pools import with ternary capture.
Neither sees a carrier. This file adds the carrier route beside
them. The two lumped routes stay as they were and now absorb the
alpha3 (KPNA4) share, which has no stock, and any carrier-free entry.

Model. Reuse the KeapImport steps of l08_kpna6 with importin alpha4
(KPNA3, the cytosolic adapter of l05_utp3): adapter binds released
cytosolic NICD1, shared KPNB1 loads the pair, and nuclear Ran-GTP
releases NICD1 inside while taking KPNB1. KPNA3 arrives in the
nucleus and returns only through the existing CSE1L cycle of
l05_utp3. Nuclear NICD1 is a new stock with three exits: ternary
capture with free RBPJ and MAML1, displacement of NCOR1 from held
RBPJ (l04_rbpj_ncor), and licensing into the FBXW7-eligible pool of
l09_aph1a. No NICD1 is made here: each unit comes from one cleavage.

What limits. Free cytosolic KPNA3, then KPNB1 and nuclear Ran-GTP.
NICD1 now competes with UTP3:MPP10 for KPNA3 and with every classical
cargo for KPNB1 and Ran-GTP, so heavy import elsewhere slows this
route and leaves more NICD1 to the lumped entries. Inside, RBPJ and
MAML1 limit capture. Uncaptured nuclear NICD1 is licensed and meets
SCF-FBXW7, so low MAML1 turns imported NICD1 over without output.
Sum released, the two carrier pairs, nuclear, ternary and eligible
states for NICD1.

Assumed. One adapter per NICD1 and the 1/(U T) steps KeapImport
borrows from KPNA1. Capture borrows the 1/(U U T) of l05_notch3 less
its import, kept equal for want of a split. Licensing uses the 1/T
of l09_aph1a. KPNA6 (alpha7), the minor carrier, is left to KEAP1.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l05_notch3 as n, l05_utp3 as carrier, l08_kpna6 as imp
from runs.contributions.l04_rbpj_ncor import NicdDisplacement, held as corepressed
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_ppara import ncor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class NicdEntry(imp.KeapImport):
    source = (
        "R-HSA-157926; PMID 20454918: NICD uses importin alpha/beta1, "
        "binding alpha3, alpha4 and alpha7. Take alpha4 (KPNA3), the "
        "adapter with a stock. Borrow the 1/(U T) binding, loading and "
        "Ran-dependent passage of l08_kpna6. Not measured."
    )


class NuclearNicdUse(Component):
    source = (
        "PMID 9604939: nuclear NICD acts with the CSL factor. Capture "
        "with free RBPJ and MAML1 borrows the 1/(U U T) pooled step of "
        "l05_notch3. Licensing to the FBXW7-eligible pool borrows the "
        "1/T delay of l09_aph1a, kinase and ATP implicit as there."
    )
    nicd: Stock = reads_amount(U)
    rbpj: Stock = reads_amount(U)
    maml: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    licensing = parameter(1 / T, nonnegative=True)
    join = cycle(rate=capture * nicd * rbpj * maml,
                 per_cycle=[spend(1, nicd), spend(1, rbpj), spend(1, maml), form(1, ternary)],
                 publish_extent=True)
    license = flow(source=nicd, target=eligible, rate=licensing * nicd)


pair, loaded = (cell.stock(cytosol, key, U) for key in ("kpna3_nicd1", "kpnb1_kpna3_nicd1"))
inside = cell.stock(nucleus, "nuclear_nicd1", U)
parts: tuple[Component, ...] = (
    NicdEntry(adapter=carrier.adapter, cargo=n.domain, pair=pair, beta=imp.target, loaded=loaded,
              ran=imp.ran_gtp, complexed=imp.complexed, inside=carrier.nuclear,
              delivered=inside).named("l04_nicd1_kpna3_import"),
    NuclearNicdUse(nicd=inside, rbpj=n.rbpj, maml=n.maml, ternary=n.complexed,
                   eligible=n.eligible).named("l04_nuclear_nicd1_use"),
    NicdDisplacement(nicd=inside, maml=n.maml, held=corepressed, ternary=n.complexed,
                     corepressor=ncor).named("l04_nuclear_nicd1_ncor1_displacement"),
    # Capture, displacement and licensing all draw nuclear NICD1, owned here.
    RemodelerAccess(pool=inside).named("l04_nuclear_nicd1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, loaded, inside)}
