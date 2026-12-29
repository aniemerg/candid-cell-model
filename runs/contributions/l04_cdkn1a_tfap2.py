"""TFAP2A activates the CDKN1A slot and TFAP2C silences it.

Reactome R-HSA-8865256 (release 99): CDKN1A gene expression is
stimulated by TFAP2A and repressed by TFAP2C. Measured on both
sides:
- Zeng et al. 1997 (Nat Genet 15:78, PMID 8988173): AP2 inhibits
  cancer cell growth and activates p21WAF1/CIP1 expression.
- Scibetta et al. 2010 (Cell Cycle 9:4525, PMID 21084835): dual
  association by TFAP2A during activation of the p21cip/CDKN1A
  promoter.
- Williams et al. 2009 (EMBO J 28:3591, PMID 19798054): AP-2gamma
  promotes proliferation in breast tumour cells by direct repression
  of the CDKN1A gene.
- Wong et al. 2012 (Mol Cell Biol 32:1633, PMID 22371483): the
  histone demethylase KDM5B collaborates with TFAP2C and Myc to
  repress p21.
None gives an occupancy, a fold change or a rate.

Both partners are now in the cell. The AP-2alpha homodimer of
l07_tfap2a runs the CDH1, TGFA, CGA, ESR1 and VEGFA contacts, and
the AP-2gamma homodimer declared in l04_egfr_tfap2c competes with
ZGPAT at the EGFR promoter. The target is the shared conditional
CDKN1A slot of l07_noc2l, whose one policy is in l07_taf3_reader and
which p53, TAp63, FOXO3 alone, the FOXO3:SMAD3:SMAD4 complex, FOXO1
and the RUNX2:HDAC6 pair already compete for.

Model. Each dimer takes a vacant slot with the open-chromatin gate
and returns it on release. The AP-2alpha state is productive at the
p21 template weight the other activators use; the AP-2gamma state
writes nothing. So the two paralogs act on the same allocation in
opposite directions, which is what the event states and what the
four papers measure separately.

What changes. With AP-2alpha supplied, p21 message and protein rise
and the CDK inhibition that follows strengthens, at the cost of the
dimer that the CDH1, TGFA, CGA, ESR1 and VEGFA contacts want. With
AP-2gamma supplied, slots are taken and silenced, so p21 falls and
the activators have fewer slots left, while the EGFR promoter loses
that dimer. Supplying both leaves the outcome to their ratio. Sum
the vacant state, these two and the other occupied states for the
slot, and count two monomer equivalents in each dimer.

Assumed. One dimer per slot and the open-dependent 1/(U T) encounter
with 2 T residence of the other CDKN1A contacts; the directions are
measured, the rates are not. The dual association of PMID 21084835
is not resolved as two contacts: one occupancy stands for it.
Silence for the AP-2gamma state is an upper bound on a repression
reported without a figure, and KDM5B and MYC, the collaborators of
PMID 22371483, are not assigned here: KDM5B has no stock and MYC's
part at this promoter is not given by these abstracts, so both are
unknown rather than zero. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_noc2l as p, transcription as tx
from runs.contributions.l04_egfr_tfap2c import dimer as gamma
from runs.contributions.l07_tfap2a import dimer as alpha
from runs.nuclear_inventory import cell, nucleus


class Ap2aP21Site(p.P21Site):
    source = (
        "PMIDs 8988173 and 21084835: AP-2alpha activates the p21 "
        "promoter. One dimer per slot. Borrow the open-dependent "
        "1/(U T) encounter and 2 T residence of the other CDKN1A "
        "contacts. No measured affinity."
    )


class Ap2aP21Output(p.P21Output):
    source = (
        "PMIDs 8988173 and 21084835, direction only. One mature CDKN1A "
        "RNA per allocated completion, as for the other activators."
    )


class Ap2gP21Site(p.P21Site):
    source = (
        "PMID 19798054: AP-2gamma directly represses CDKN1A. One dimer "
        "per slot, the same contact values, and no output from the "
        "occupied slot, an upper bound on the repression."
    )


activating, silenced = states = tuple(cell.stock(nucleus, key, U) for key in (
    "cdkn1a_tfap2a_dimer", "cdkn1a_tfap2c_dimer",
))
# The two dimers keep their one policy each in l07_tfap2a and
# l04_egfr_tfap2c, and the CDKN1A slot its own in l07_taf3_reader.
# Each state here is drawn only by its own release.
parts: tuple[Component, ...] = (
    Ap2aP21Site(free=alpha, vacant=p.vacant, bound=activating, opened=ac.opened,
                closed=ac.closed).named("l04_cdkn1a_tfap2a_contact"),
    Ap2aP21Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=activating, message=p.message).named("l04_cdkn1a_tfap2a_output"),
    Ap2gP21Site(free=gamma, vacant=p.vacant, bound=silenced, opened=ac.opened,
                closed=ac.closed).named("l04_cdkn1a_tfap2c_contact"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
