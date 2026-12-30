"""O14807. MRAS carries a geranylgeranyl group, not a farnesyl one.

The signed edge resolved. OmniPath records FNTB, and separately FNTA, as
positive regulators of MRAS, on PMID 24294527 (Mattingly, ISRN Oncol
2013:536529), a review of Ras as a therapeutic target that mentions
neither subunit nor M-Ras and reports no mechanism; it also frames
farnesyltransferase inhibition as a drug strategy, which is outside this
cell. The annotation that does resolve the step contradicts the
farnesyl reading: UniProtKB O14807 marks Cys205 of the 208-residue chain
as S-geranylgeranyl cysteine and as a cysteine methyl ester, with
residues 206-208 removed in the mature form, and gives the location as
cell membrane, lipid-anchor, cytoplasmic side. The C-terminal motif is
CVIL, and a leucine in the X position is the geranylgeranyltransferase-I
signal, not the farnesyltransferase one. So the enzyme is GGTase-I,
whose alpha subunit is FNTA, shared with farnesyltransferase, while
FNTB, the farnesyltransferase beta subunit, is not part of it. FNTA
therefore sits on the right enzyme and FNTB does not; neither edge is
supported by the record that carries it, and what is implemented here
is the annotated chemistry.

What is built. The cell already holds active GGTase-I and the GGPP
donor in l05_ggtase, where they prenylate RhoA, and the RCE1 protease in
l12_lmnb1. This module adds an unprenylated MRAS cohort, transfers one
C20 group onto it from GGPP with one PPi released, and lets RCE1 remove
the VIL tripeptide into the shared ras_caax_tripeptides pool of
l07_ras_caax, which is where the other Ras-family CAAX tails go.

What another component sees. Each MRAS processed takes one GGPP and
occupies GGTase-I, both shared with the RhoA route of l05_ggtase, so
less soluble and membrane RhoA is made and the ARHGAP18 and EDNRA routes
that read membrane RhoA respond; GGPP is also shared with the GGTase-III
route of l11_ykt6 and the phosphatase route of l03_nudt18, and one PPi
joins the shared cytosolic pool. RCE1 is shared with the lamin B1, lamin
B2, CDC42 and HRAS/KRAS chains.

Where this stops, and why. The annotated methyl ester at Cys205 is the
next step and is deliberately not added: ICMT's S-adenosylmethionine
pool in l01_icmt has several consumers already, among them both lamins,
CDC42 and the two RAS chains, and carries no allocation policy, so a
further consumer should wait until that pool has one. Only the methyl
ester leaves the ER in l07_ras_caax, so this chain ends at the cleaved,
unmethylated form rather than reaching the membrane, and no link is made
to the mras_gtp_pulse of l10_mras: membrane association would not imply
GTP loading, as l05_ggtase notes, and this cell has no MRAS exchange
factor. Both gaps are unknown here, not zero.

Values. Annotated, not measured here: the C20 lipid at Cys205, the
removed 206-208 tripeptide and the CVIL motif (UniProtKB O14807).
Borrowed: the 1/(U^2 T) prenyl transfer of l12_fntb's CargoPrenylation,
which equals the transfer constant l05_ggtase uses for RhoA at unit
enzyme and donor, and the 1/(U T) RCE1 cleavage of l12_lmnb1. Assumed:
one accessible prenylation site per chain, buffered zinc and protons, an
effective supply of the unprenylated cohort off by default, and a 20 T
precursor lifetime. The hepatocyte total of 6.45e+04 copies/cell for
O14807 (PMID 35579278 EV2 Tab3 row 2129) is a whole-cell count in one
tissue with no mapping to this cell's U and does not say what fraction
is unprenylated, so it is not converted.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import l07_ras_caax as caax, l12_lmnb1 as lam
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l05_ggtase import active as ggtase, ggpp
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_fntb import CargoPrenylation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MrasPrenylation(CargoPrenylation):
    source = (
        "UniProtKB O14807: S-geranylgeranyl cysteine at Cys205, CVIL "
        "motif, so GGTase-I and GGPP rather than farnesyltransferase "
        "and FPP. Keep the 1/(U^2 T) transfer of l12_fntb, the same "
        "constant l05_ggtase uses for RhoA at unit enzyme and donor, "
        "with one C20 group per CAAX cysteine and one PPi released. "
        "The enzyme is read, not spent, so it keeps working."
    )


class MrasCleavage(lam.LaminCleavage):
    source = (
        "UniProtKB O14807: residues 206-208 removed in the mature form. "
        "Borrow the l12_lmnb1 RCE1 cleavage at 1/(U T) with water "
        "buffered, as l07_ras_caax does for HRAS and KRAS. The released "
        "tripeptide joins the shared Ras CAAX pool there."
    )


precursor, lipidated, cleaved = states = tuple(cell.stock(cytosol, name, U) for name in (
    "unprenylated_mras", "geranylgeranyl_pro_mras", "er_cleaved_geranylgeranyl_mras",
))
parts: tuple[Component, ...] = (
    MrasPrenylation(enzyme=ggtase, precursor=precursor, lipid=ggpp, mature=lipidated,
                    ppi=ppi).named("l12_mras_geranylgeranylation"),
    MrasCleavage(enzyme=lam.rce1, lipidated=lipidated, cleaved=cleaved,
                 fragment=caax.fragment).named("l12_mras_rce1_cleavage"),
    Access(pool=lipidated).named("l12_geranylgeranyl_pro_mras_access"),
    Access(pool=cleaved).named("l12_cleaved_mras_access"),
    synthesis(precursor, 0 * U / T, source=(
        "Optional unprenylated MRAS cohort, off by default. No Translation "
        "makes MRAS in this cell and l10_mras supplies only a loaded pulse "
        "with no turnover, so this file owns the precursor supply."
    )),
    degradation(precursor, 0.05 / T, source=(
        "Assume a 20 T precursor lifetime, the convention for the other "
        "unsupplied cohorts here. Prenylated and cleaved forms are protected."
    )),
)
# GGPP is spent by RhoA prenylation in l05_ggtase, by l11_ykt6, by
# l03_nudt18 and now here, so its owner carries the one allocation policy
# for it. The GGTase-I enzyme and RCE1 are read, not spent, and the
# tripeptide pool is only formed, so none of those gains a policy.
# Compare membrane RhoA, free GGPP and cleaved MRAS across the
# unprenylated MRAS cohort at fixed GGTase-I and donor.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

parts = (*parts, *shared_draws(precursor))
