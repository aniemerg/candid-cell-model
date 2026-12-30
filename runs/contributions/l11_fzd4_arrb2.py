"""WNT5A-driven CK1epsilon phosphorylation of receptor-bound DVL2 opens an
ARRB2 route that delivers FZD4 into the existing internal pool.

R-HSA-5138433 (Reactome human release 99, WNT5A-dependent internalization
of FZD4) lumps p-DVL2 recruitment of AP-2 and of beta-arrestin 2 into one
event. The DVL2-mu2 contact and its DNM1 scission are already l11_dvl2's
(PMID 17199046 Yu et al. Dev Cell 2007 12:129-141; PMID 20947020 Yu et al.
Structure 2010 18:1311-1320), so this module adds the two steps of that
event that the cell does not yet have:

  1. CK1-dependent DVL2 phosphorylation induced by WNT5A. PMID 17244651
     (Bryja et al., J Cell Sci 2007 120:586-595) shows Wnt-5a raises the
     phosphorylated DVL species and that the CK1 inhibitor D4476 blocks it.
     Reuse the cytosolic active_csnk1e stock and its access policy from
     l07_ck1e rather than declaring a second CK1 pool.
  2. p-DVL2-dependent ARRB2 recruitment. PMID 12958364 (Chen et al.,
     Science 2003 301:1391-1394) shows Wnt5A-stimulated FZD4 endocytosis in
     HEK293 needs DVL2 and beta-arrestin 2, and that DVL2 phosphorylation
     accompanies the DVL2-beta-arrestin-2 association.

What changes and what another component sees. Surface pcp_fzd4_dvl2
(l11_dvl2) falls while internal_fzd4_dvl2 rises: the same source feeds the
AP-2/EPN3 scission route there and the arrestin route here, through the
existing pcp_fzd4_dvl2 access policy. available_arrb2 (owned by
l11_avpr2_arrb) falls while the complex sits at the surface and is returned
on arrival, so the carrier is the pool V2R (l11_avpr2_arrb) and ADRB2
(l11_adrb2_arrb) compete for. Entry spends one shared l11_aak1 neck, one
bud-ready membrane unit, one GTP, and returns clathrin, EPN3/PIP2 and AMPH,
so other cargo in that queue sees fewer pits. One ATP becomes ADP per
phosphorylated complex and one Pi returns at delivery.

Suggested comparison, not run here: at fixed FZD4-DVL2 supply and a WNT5A
pulse, vary active_csnk1e between 0 and 0.5 U (the l07_ck1e range) and read
internal_fzd4_dvl2, available_arrb2 and AVPR2/ADRB2 entry. With WNT5A at 0
the route is silent and only the l11_dvl2 AP-2 route runs.

Counts. Each docked unit holds one CK1epsilon and one FZD4-DVL2. primed,
selected, captured and entered each hold one FZD4, one DVL2 and one DVL2
phosphate; selected onward also holds one ARRB2; captured additionally
holds a complete l11_aak1 neck. Delivery lumps ARRB2 release and DVL2
dephosphorylation with a 1 T delay and returns the phosphate to
phosphate_c, so the merged internal_fzd4_dvl2 state matches l11_dvl2's and
no phosphate disappears.

Values. Measured and not mapped: hepatocyte AP-2 abundance (AP2A2 1.94e5,
AP2B1 4.69e5 copies/cell, PMID 35579278 EV2 Tab3 rows 2772 and 4933) and
AP-2/CLTA half-lives of 38-92 h in two replicates (PMID 29449567 Data 2);
neither fixes U or T, and the AP-2 subunits and the pit are declared in
l11_ap2a1/a2/b1/m1 and l11_aak1, so nothing is added for them here. The
retinal and neuronal FZD4 contexts of the cited experiments are not
hepatocyte, so these totals are not transferred. Borrowed: 1/(U T)
encounter and 2 T residence for kinase docking (l07_ck1clock through
l07_ck1e), 1/(U T) transfer per bound client at unit ATP (l07_ck1e
DegronTransfer), ADRB2/V2R arrestin kinetics and the shared arrestin entry
step (l11_adrb2_arrb, l11_ubqln2). Assumed: one effective phosphate stands
for the DVL2 hyperphosphorylation the sources detect as a mobility shift;
half-maximal phosphorylation at 1 U WNT5A, borrowing the WNT3A term in
l06_dvl2, because the reports titrate Wnt-5a medium rather than give a
concentration; WNT5A acts as an occupancy proxy and is not consumed, which
absorbs the unresolved WNT5A-FZD4-ROR2 complex; the optional WNT5A supply
is 0 U/T with a 0.1/T clearance standing for washout, and 0 U start is the
reference condition, not an unknown.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount,
)
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l07_ck1e import kinase
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_aak1 import neck, bud, amph, dynamin, membrane
from runs.contributions.l11_adrb2_arrb import AdrenergicArrestin
from runs.contributions.l11_avpr2_arrb import arrestin
from runs.contributions.l11_dvl2 import paired, internal
from runs.contributions.l11_gapvd1 import coated
from runs.contributions.l11_ubqln2 import ArrestinSelection, epn1, occupied
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DishevelledDocking(NucleosomeContact):
    source = (
        "PMID 17244651 CK1-dependent DVL phosphorylation after Wnt-5a. "
        "Borrow the l07_ck1e unit-input 1 T encounter and 2 T residence. "
        "Restrict access to receptor-bound DVL2 as the event requires; no "
        "claim about free cytosolic DVL2, which l06_dvl2 holds."
    )


class DishevelledPhosphorylation(Component):
    source = (
        "PMID 17244651 with PMID 12958364. Borrow the l07_ck1e CK1delta "
        "1/(U T) transfer per bound client at unit ATP and resolve one "
        "effective phosphate. The saturating WNT5A term is an occupancy "
        "proxy, half-maximal at 1 U as for WNT3A in l06_dvl2; the ligand "
        "is read, not consumed, because the WNT5A-FZD4-ROR2 complex is "
        "not resolved. l11_fzd5_ror2 does resolve a ternary complex on the "
        "pool, where its own event names WNT5A as an input, and spends one "
        "ligand per complex; the two treatments are deliberate. The kinase "
        "is returned with each transfer."
    )
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    write = cycle(
        rate=transfer * bound * atp * ligand / (1 * U + ligand),
        per_cycle=[move(1, bound, primed), form(1, enzyme), move(1, atp, adp)],
        publish_extent=True,
    )


class ArrestinRecruitment(AdrenergicArrestin):
    source = (
        "PMID 12958364 beta-arrestin 2 recruitment to phosphorylated DVL2 "
        "and its requirement for Wnt5A-stimulated FZD4 internalization. "
        "Borrow the ADRB2 one arrestin per phosphorylated complex, 1/(U T) "
        "encounter, 2/T access to the primed cohort and 1 T release. The "
        "release step lumps ARRB2 return with DVL2 dephosphorylation, "
        "which the sources do not time, and hands the receptor to the "
        "l11_dvl2 internal pool."
    )


wnt5a, docked, primed, selected, captured, entered = (
    cell.stock(cytosol, name, U) for name in (
        "extracellular_wnt5a", "csnk1e_pcp_fzd4_dvl2", "p_dvl2_pcp_fzd4",
        "p_dvl2_fzd4_arrb2", "p_dvl2_fzd4_arrb2_neck", "internal_p_dvl2_fzd4_arrb2",
    )
)
parts: tuple[Component, ...] = (
    DishevelledDocking(reader=kinase, free=paired, bound=docked).named("csnk1e_fzd4_dvl2_docking"),
    # Both the docking release and the transfer draw on this complex.
    Access(pool=docked).named("csnk1e_fzd4_dvl2_access"),
    DishevelledPhosphorylation(bound=docked, enzyme=kinase, primed=primed, ligand=wnt5a,
                               atp=atp_c, adp=adp_c),
    # The share on the primed cohort comes with this component; ARRB2 keeps
    # the single policy declared with its stock in l11_avpr2_arrb.
    ArrestinRecruitment(receptor=primed, free=arrestin, selected=selected, entered=entered,
                        endosome=internal, pi=phosphate_c),
    ArrestinSelection(epsin1=epn1, inhibited=occupied, surface=selected, pit=neck,
                      captured=captured, internal=entered, membrane=bud, patch=coated,
                      epsin=membrane, coat=lattice, adaptor=amph, team=dynamin,
                      donor=gtp, released=gdp, pi=phosphate_c).named("l11_fzd4_arrb2_entry"),
    synthesis(wnt5a, 0 * U / T, source="Optional WNT5A arrival; this cell translates no WNT5A."),
    degradation(wnt5a, 0.1 / T, source="Assume a 10 T ligand clearance, as for surface FZD5."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (wnt5a, docked, primed, selected, captured, entered)}

parts = (*parts, *shared_draws(wnt5a))
