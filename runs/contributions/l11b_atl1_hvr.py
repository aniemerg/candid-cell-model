"""HVR phosphorylation splits the ATL1 cohort at tethering, not at fusion.

UPM-Q8WXF7 asks which compartment or binding surface gains the
phosphorylated form of ATL1 and how that changes a reaction there or at
its origin, with the protein conserved across states.

Resolved from the source. UniProtKB 2026_04 Q8WXF7 PTM comment, verbatim:
"Phosphorylated. Phosphorylation, by different kinases, of the
N-terminal hypervariable region (HVR) regulates the ATL1-mediated
membrane tethering step" (ECO:0000269|PubMed:34546351). The same entry's
DOMAIN comment: the HVR "regulates ATL1-mediated membrane tethering by
organizing ATL1 into a lattice structure on the same membrane. It does
not affect GTP hydrolysis or membrane fusion." The cited work is Kelly,
Byrnes, Neela, Sondermann and O'Donnell, J Cell Biol 2021,
220:e202104128 (doi 10.1083/jcb.202104128), an X-ray structure with GDP
and Mg(2+) plus mutagenesis of Ser-10, Ser-22 and Ser-23, the three HVR
phosphoserines the entry lists. Subcellular location for both states is
the ER membrane, where the lattice forms in cis, so the surface that
gains this form is the same ER membrane leaflet ATL1 already sits in,
not a new compartment.

What that fixes in the existing cell. l08_atl1 models ATL1 as pair
equivalents that spend two GTP per fusion attempt and draws its apposed
contacts from a fixed 0.5 U pulse, with no step that makes a contact:
tethering, the step the annotation says this PTM regulates, was absent.
This file adds it, and splits the cohort exactly where the entry says
the split belongs.

- Tethering (`HvrTethering`) forms apposed contacts at a rate set by the
  lattice-competent, HVR-unphosphorylated pair equivalents. Contacts
  count apposition events, not material; no material is created, and the
  pair equivalents are read and retained, as l08_atl1 already treats them
  in fusion.
- Fusion is deliberately unchanged between the states. Because the entry
  says the HVR does not affect GTP hydrolysis or membrane fusion, the
  phosphorylated pool is given its own instance of l08_atl1's own
  AtlastinFusion on the same contacts, fused and GTP stocks, with the
  same coefficients, rather than being excluded from fusion. Both states
  therefore fuse identically and spend the same two GTP per attempt from
  the pool l08_atl1 notes is shared with eIF2 reloading.
- The protein is conserved: phosphorylation and dephosphorylation move
  pair equivalents between the two stocks and never consume them.

The replaceable choice. The entry states that HVR phosphorylation
"regulates" tethering without giving a direction, and attributes the
cis lattice to the HVR itself. This file takes the reading that the
phosphorylated HVR is the lattice-incompetent state, so `competence` is
0 for it by default and `tether` acts only on the unphosphorylated pool.
If the paper's sign is the opposite, `competence` is the one parameter to
change; at `writing` 0 the cell reverts to a single unphosphorylated
cohort and only the new tethering step remains.

Rates and what the effective terms absorb. Measured: the sites (Ser-10,
Ser-22, Ser-23) and the step regulated. No kinase is named by the entry
("by different kinases") and no phosphatase is named at all, so neither
enzyme can be given an abundance in its compartment here; both legs are
effective rates, assumed at 0.2/T writing and 0.2/T erasure, which hold
roughly half the cohort in each state at the reference condition and
absorb the unidentified kinases, their regulation and the opposing
phosphatase as single first-order terms. One ATP is debited per site
written, which is the only material cost this module adds; three sites
are lumped as one effective modification, so that ATP debit is a
lower bound. Borrowed: the 1/(U T) tethering coefficient from l08_atl1's
own fusion attempt scale, giving one contact per T at unit competent
pairs, and its 0.1/T loss for the phosphorylated pool so the two states
share one lifetime. None of these is a prediction.

Policies added with their stocks, in l08_atl1, the declaring file, because
this change adds a second draw to each: `er_active_atl1_pair_equivalents`
(its degradation and this phosphorylation) and `er_apposed_contacts` (the
original fusion instance and the one for the phosphorylated state).

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l08_atl1 import AtlastinFusion, contacts, fused, pairs
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class HvrPhosphorylation(Component):
    source = (
        "Q8WXF7 PTM, UniProtKB 2026_04: HVR phosphorylation at Ser-10, "
        "Ser-22 and Ser-23 regulates the ATL1-mediated tethering step "
        "(PubMed 34546351, Kelly et al., J Cell Biol 2021, X-ray structure "
        "and mutagenesis). Measured: the sites and the regulated step. The "
        "entry names no kinase ('by different kinases') and no phosphatase, "
        "so no enzyme abundance is modeled on either leg; the two effective "
        "0.2/T rates absorb the unidentified kinases, their upstream "
        "regulation and the opposing phosphatase, and are the first thing "
        "to replace when a kinase is identified. The three sites are lumped "
        "into one effective modification, so the one ATP per event is a "
        "lower bound on the real cost. Pair equivalents are moved, never "
        "consumed, so the cohort is conserved across both states."
    )
    bare: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    writing = parameter(0.2 / T, nonnegative=True)
    erasure = parameter(0.2 / T, nonnegative=True)
    half = parameter(1 * U, nonnegative=True)
    write = cycle(rate=writing * bare * atp / (half + atp),
                  per_cycle=[move(1, bare, modified), move(1, atp, adp)],
                  publish_extent=True)
    erase = cycle(rate=erasure * modified,
                  per_cycle=[move(1, modified, bare)], publish_extent=True)


class HvrTethering(Component):
    source = (
        "Q8WXF7 DOMAIN, UniProtKB 2026_04: the HVR organizes ATL1 into a "
        "lattice on the same membrane and regulates tethering without "
        "affecting GTP hydrolysis or fusion (PubMed 34546351). l08_atl1 "
        "took apposed contacts as a fixed pulse with no step that makes "
        "one; this is that step. First order in lattice-competent pairs at "
        "an assumed 1/T, one contact per T at unit pairs, on the scale of "
        "l08_atl1's own attempt coefficients; no tethering rate is "
        "reported, so this is a placeholder. Contacts count "
        "apposition events in the ER membrane, not material, and the pair "
        "equivalents are read and retained exactly as l08_atl1's fusion "
        "reads them. `competence` scales the phosphorylated pool's "
        "contribution: 0 is the reading that the phosphorylated HVR cannot "
        "form the cis lattice, and is the one parameter to change if the "
        "paper's sign is the opposite."
    )
    competent: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    contacts: Stock = reads_amount(U)
    tether = parameter(1 / T, nonnegative=True)
    competence = parameter(0, nonnegative=True)
    appose = cycle(rate=tether * (competent + competence * phosphorylated),
                   per_cycle=[form(1, contacts)], publish_extent=True)


phospho = cell.stock(cytosol, "er_hvr_phospho_atl1_pair_equivalents", U)
parts: tuple[Component, ...] = (
    HvrPhosphorylation(bare=pairs, modified=phospho, atp=atp_c, adp=adp_c).named(
        "l11b_atl1_hvr_phosphorylation"),
    HvrTethering(competent=pairs, phosphorylated=phospho, contacts=contacts).named(
        "l11b_atl1_hvr_tethering"),
    # Fusion is state-independent per the entry: the same component, the same
    # coefficients, the same contacts, fused and GTP stocks.
    AtlastinFusion(pairs=phospho, open_contacts=contacts, fused=fused, donor=gtp,
                   spent=gdp, phosphate=phosphate_c).named("l11b_atl1_phospho_fusion"),
    degradation(phospho, 0.1 / T, source="Borrow l08_atl1's 10 T pair-equivalent lifetime so "
                "both HVR states share one loss. No synthesis here: l08_atl1 owns supply of "
                "the cohort and this state is only ever reached from it."),
)
start: dict[Stock, Quantity] = {phospho: 0 * U}

parts = (*parts, *shared_draws(phospho))
