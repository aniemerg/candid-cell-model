"""LAR dephosphorylates p130Cas, strips it off the adhesion complex and
leaves it short-lived, so CRK comes free and less Cas comes back.

The step behind the signed edge. The edge itself establishes nothing, so
the record was read. PMID 10320483 (Weng 1999 Genes Cells, mammalian
tissue culture cells) is the one that carries the mechanism: LAR
specifically dephosphorylates and destabilizes p130Cas; overexpressing
LAR lowers steady-state p130Cas by reducing both its tyrosine
phosphorylation and its stability; phosphatase-domain deletions have no
effect and phosphatase inhibitors block the loss, so the destabilization
is downstream of the catalytic step; LAR and p130Cas co-localize along
stress fibres and at focal adhesions, and LAR overexpression removes
p130Cas from focal adhesions without altering focal adhesion assembly.
PMID 10822386 (Wang 2000 Oncogene, inducible LAR in human cells) adds
that LAR lowers EGF-induced p130Cas phosphorylation and its GRB2
complex, which supports the same catalytic step on a different input.
PMID 15588985 is a methods review of substrate trapping and supports
only how such substrates are identified, not this pair.

So three things are supported and modelled here, in that order: the
dephosphorylation, the removal from the adhesion complex, and the
shortened life of the dephosphorylated form. Nothing is modelled for
apoptosis, GRB2 or MAPK, which this cell does not connect here.

What changes for a downstream partner. runs.contributions.l02_cas holds
BCAR1, SH2D3C and one CRK set in the CPX-12912 adhesion complex. The
measured removal of p130Cas from adhesions is modelled as LAR
dephosphorylating the assembled Cas, which releases the complex and
hands SH2D3C and the CRK set back free while the Cas leaves as the
dephospho form. Adhesion assembly itself is untouched, matching the
report: the IPP bridge proxy and the recruitment law stay exactly as
that module wrote them. Free CRK is what many other routes read, among
them runs.contributions.l11_rapgef1, l10_ptk6, l05_musk, l01_dab1 and
l06_irs4, so the release is visible well outside this file.

What another component sees, by stock:

* runs.contributions.l02_cas owns mobile phospho-BCAR1 and the adhesion
  complex. The phospho pool already carries the policy l10_ptpn12
  declared on it, so LAR and PTPN12 share it. The adhesion complex
  gained its second consumer here, so that file now carries the finite
  ceiling it needs, and spontaneous dispersal and LAR stripping share
  it rather than drawing independently.
* runs.contributions.l10_ptpn12 owns the mobile dephospho pool and
  already resets the phospho pool with PTP-PEST. LAR is a second
  phosphatase on the same substrate, not a copy of that route: it is
  membrane-anchored, it also acts on the assembled complex, and it is
  the one tied to loss of the protein. The dephosphorylation step here
  reuses that module's own CasDephosphorylation class rather than
  restating its law.
* runs.contributions.l02_ptprf owns active surface LAR, its supply and
  its loss. The enzyme is read and retained by both routes, here and on
  the insulin receptor there, so the two substrates do not compete for
  it materially in this cell; what a run varies is the one enzyme
  amount feeding both. The packet's measured PTPRF half-lives, 29.038
  and 36.544 h in non-dividing primary human hepatocytes (Mathieson
  2018, PMID 29449567, Data 2 row 7312), are a gene-level match from a
  tissue chosen for neither focal adhesions nor LAR signalling. They are
  not mapped to T and not used: l02_ptprf already owns LAR loss at
  0.1/T, and a second loss would double-count it.
* The dephospho pool is drawn on by junctional NPHP1 and NPHP4
  sequestration (l05_nphp1, l12_nphp4), by the FAK and PYK2 marking
  routes (l01_fak_cas, l01_pyk2_cas) and by l12_bcar3. Giving it a
  lifetime means all of them now see a pool that drains, so BCAR1 is no
  longer conserved across a run.
* Phosphate goes to the shared cytosolic pool of
  runs.contributions.l10_nak, as in l10_ptpn12.

Reconciling the two reported locations. LAR is annotated to the
membrane and BCAR1 to the cell junction and focal adhesion. The enzyme
pool reused here is l02_ptprf's active surface LAR, described there as
preactivated surface LAR acting at the cytosolic face, which is the
side the Cas substrate is on; the record's own co-localization at focal
adhesions is what licenses the second step on the assembled complex.

Conditional on the relevant state: both steps need surface LAR, which
l02_ptprf leaves at zero by default, so in the reference cell neither
runs and the BCAR1 lifetime below is the only change that persists.

Suggested comparison, once runs are enabled again: at the l02_cas
starting pools, vary active surface LAR from 0 to 1 U and read the
adhesion complex, free CRK, mobile phospho and dephospho BCAR1 and the
total BCAR1 remaining; then repeat with PTPN12 supplied, which should
lower the phospho pool by the same route without stripping adhesions.
Nothing here predicts migration, adhesion turnover or apoptosis.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_cas import adaptor, cas, crk, local
from runs.contributions.l02_ptprf import lar
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_ptpn12 import CasDephosphorylation, bare
from runs.protein_turnover import degradation


class AdhesionStrip(Component):
    """LAR dephosphorylates the assembled Cas and the complex lets go."""

    source = (
        "Measured, PMID 10320483: LAR and p130Cas co-localize at focal "
        "adhesions and along stress fibres, and LAR overexpression "
        "removes p130Cas from focal adhesions without altering focal "
        "adhesion assembly. Direction only; no rate, affinity or site "
        "count is reported, so none is taken. Borrowed: the "
        "0.5/(U T) activity of l10_ptpn12.CasDephosphorylation, itself "
        "matched there to the l02_cas displacement hazard, so the "
        "assembled and the mobile substrate are dephosphorylated on "
        "equal assumed terms and any difference comes from how much of "
        "each there is. Assumed: one exposed phosphotyrosine per Cas, "
        "the same single modelled site l10_ptpn12 and l02_ptprf each "
        "use, so one phosphate is released per event; what that "
        "absorbs is the real substrate-domain repeat, roughly fifteen "
        "YxxP sites, and any partial dephosphorylation that would "
        "weaken rather than break the CRK contact. Assumed: losing "
        "that site is enough to release the whole complex, which is "
        "what l02_cas already assumes for spontaneous dispersal, so "
        "SH2D3C and the CRK set come back whole and only the Cas "
        "leaves in a different state. Adhesion assembly is not "
        "touched, matching the record. The enzyme is retained through "
        "every event and hydrolysis water is buffered."
    )
    enzyme: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    strip = cycle(
        rate=activity * enzyme * assembled,
        per_cycle=[spend(1, assembled), form(1, stripped), form(1, partner),
                   form(1, effector), form(1, pi)],
        publish_extent=True,
    )


class LarCasReset(CasDephosphorylation):
    """The same law as PTP-PEST, run by the surface phosphatase."""

    source = (
        "Reuses l10_ptpn12.CasDephosphorylation unchanged, including "
        "its 0.5/(U T) dilute-substrate activity and its single "
        "modelled phosphotyrosine, so the two phosphatases act on the "
        "mobile pool on identical assumed terms. Measured, PMID "
        "10320483 and PMID 10822386: LAR dephosphorylates p130Cas in "
        "vivo and preferentially in vitro, and lowers EGF-induced "
        "p130Cas phosphorylation in inducible human cells. Neither "
        "gives a rate or a Km, so none is taken. What this leaves out: "
        "any preference of LAR for the adhesion-localized substrate "
        "over the mobile one, which the record suggests by "
        "co-localization but does not measure."
    )


# Owned here: nothing new. Every pool is someone else's, and the one
# thing added is the missing lifetime of the dephosphorylated form.
parts: tuple[Component, ...] = (
    LarCasReset(enzyme=lar, mobile=cas, bare=bare,
                pi=phosphate_c).named("l02b_lar_cas_reset"),
    AdhesionStrip(enzyme=lar, assembled=local, stripped=bare, partner=adaptor,
                  effector=crk, pi=phosphate_c).named("l02b_lar_adhesion_strip"),
    # The destabilization. PMID 10320483 shows LAR lowers steady-state
    # p130Cas by reducing its stability, phosphatase-dependently, so
    # the dephosphorylated form is the one that is lost and the
    # phosphorylated and assembled forms are protected. No module owned
    # a BCAR1 lifetime before, so this is the only one, and l10_ptpn12
    # declares loss for its enzyme only. Measured half-life: none for
    # BCAR1 in the packet, which gives PTPRF's instead. Assumed: a 10 T
    # mean life for the bare form, the house value for an unprotected
    # free protein, used by l02_ptprf for LAR itself. What the single
    # coefficient absorbs is the unidentified ubiquitin ligase and the
    # proteasome step behind it, which the record does not name; an
    # identified ligase would replace this with a tagging and delivery
    # route like the one in l02b_asb7_psrc1.
    degradation(bare, 0.1 / T, source=(
        "PMID 10320483, LAR destabilizes dephosphorylated p130Cas. "
        "Assumed 10 T mean life for the bare form only, borrowed from "
        "l02_ptprf; the ligase and proteasome step is lumped into it."
    )),
)
# No stock is declared here, so there is no starting amount to set. One
# BCAR1 is counted across the mobile phospho pool, the mobile dephospho
# pool, the adhesion complex and the junctional NPHP1 and NPHP4 states,
# and now leaves that balance only through the loss above.
start: dict[Stock, Quantity] = {}
