"""Does the supply of the short EB1-binding myomegalin isoform limit a
nucleating pericentrosomal complex?

Q5VU43 (PDE4DIP) with Q96SN8 (CDK5RAP2). PMID 29162697 (Bouguenina
et al. 2017, PNAS 114:E10687-E10696) mapped the EB1 interactome in
cultured human cells and found a short myomegalin isoform, SMYLE,
that binds EB1 through an SxIP motif and sits in one complex with
AKAP9 (AKAP450) and CDK5RAP2. SMYLE links that complex to gamma-TuRC.
Depleting SMYLE by siRNA, or breaking either its EB1 contact (SxIP
point mutant) or its AKAP9 contact, lowered microtubule nucleation
and stabilization at the leading edge and left astral microtubules
defective. The study reports no rate constant, affinity or
stoichiometry, so every number below is borrowed or assumed.

Direct contact against shared membership. The two contacts whose
point mutants were tested, EB1:SMYLE and SMYLE:AKAP450, are modeled
here as direct bonds, each its own step. CDK5RAP2 is modeled as
shared membership only: it enters the SMYLE:AKAP450 scaffold through
the AKAP450 contact its own CM2 motif makes (PMID 20466722, Wang
et al. 2010, JBC 285:22658-22665, cultured human cells, deletion
mapping), not through a bond with myomegalin, for which the record
offers no direct evidence. A CDK5RAP2 unit therefore enters only
after AKAP450 is present, and withdrawing AKAP450 strips CDK5RAP2
from the complex even where SMYLE is intact. That is the structural
consequence of the choice and the thing to revisit if a direct
PDE4DIP:CDK5RAP2 contact is shown.

Assembly drives activity, with no rate multiplier. Only the complete
EB1:SMYLE:AKAP450:CDK5RAP2 complex carrying fourteen gamma-tubulin
equivalents adds polymer; every partial state is inert, so losing any
one partner removes the activity rather than scaling it. The CM1 /
gamma-TuNA stimulation of an already recruited ring is still left
out, as in l12_cm_mmg and l01_cdk5rap2_akap9, so this module stays
comparable with those. Partial ring closure by CDK5RAP2 (PMID
39321808, Dev Cell 2024) is the replaceable next step for that factor
and would be one multiplier shared by all three modules.

Cohorts stay separate, following l12_cm_mmg, which keeps its
CM1-bearing Golgi isoform apart from the CAMSAP2-facing cohort of
l12_camsap2. SMYLE is the short EB1-binding isoform and owns its own
pool, supply and loss here. The CAMSAP2-facing cohort keeps its
single loss in l01b_pde4dip_akap9.

What other components see. Each assembled unit holds one EB1 dimer
away from l12_mapre1 tip pairs, l01_kif18b astral capture and the
l02_cep43_eb1 centriolar route; one mobile AKAP450 away from Golgi
GM130 docking in l02_akap9, and so from l12_camsap2 end anchoring and
l12_cm_mmg ring retention; one mobile CDK5RAP2 away from CEP72/SPAG5
satellite delivery in l12_cep72 and from Golgi capture in
l01_cdk5rap2_akap9; and fourteen gamma-tubulin equivalents away from
the shared l05_brsk1 pool. Growth draws l06_ift74 soluble dimers into
the common lattice. Every one of these is returned on release.

Units and provenance. Measured: the contacts, their mutants and the
depletion phenotype (PMID 29162697); the CM2:AKAP450 contact (PMID
20466722); fourteen gamma-tubulins per human ring (PMID 38609661, via
l01_nme7). Borrowed: 1/(U T) association and 0.5/T release, i.e. a
2 T dwell, from the l02_akap9 Golgi scaffold steps and the
l07_esbaf45 convention used by l12_cm_mmg; the saturating growing-end
factor lattice/(1 U + lattice) from l12_mapre1, which keeps the rate
finite with no lattice; basal growth per gamma equivalent from the
l05_brsk1 capture instance, so a change there reaches this complex;
the assumed 6 h unpaired-myomegalin half-life at 10 min per T from
l01b_pde4dip_akap9. Assumed: one of each partner per complex, and
that free SMYLE alone is the cohort that turns over.

Illustrative comparison, not a prediction. At fixed lattice, soluble
dimers and gamma, supply SMYLE at 0, 0.5 and 1 U and compare
assembled complexes, added polymer, free EB1, Golgi GM130:AKAP450 and
centrosomal CDK5RAP2 delivery. Repeat with EB1 held at zero to stand
for the SxIP mutant, and with AKAP450 held at zero to separate direct
contact from shared membership. Implemented and parse-checked only;
not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01b_pde4dip_akap9 import unpaired
from runs.contributions.l02_akap9 import mobile as akap450
from runs.contributions.l05_brsk1 import capture, gamma
from runs.contributions.l06_ift74 import polymer, soluble
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cep72 import mobile as cdk5rap2
from runs.contributions.l12_mapre1 import eb1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SmyleAssembly(Component):
    source = (
        "PMID 29162697 gives the EB1:SMYLE and SMYLE:AKAP450 contacts "
        "and the loss of function when either is broken, with no "
        "kinetics. PMID 20466722 gives the CM2:AKAP450 contact that "
        "admits CDK5RAP2. Assume one partner of each kind per complex. "
        "Borrow 1/(U T) association and 0.5/T release, a 2 T dwell, "
        "from the l02_akap9 scaffold steps. Borrow the saturating "
        "growing-end factor from l12_mapre1 so EB1 marking needs "
        "lattice and the rate stays finite when there is none. No "
        "binding order beyond the AKAP450 prerequisite is claimed."
    )
    eb1: Stock = reads_amount(U)
    smyle: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    tip: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    whole: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    # Direct contact one: the SxIP motif on a growing, EB1-marked end.
    mark = cycle(rate=association * eb1 * smyle * lattice / (1 * U + lattice),
                 per_cycle=[move(1, eb1, tip), spend(1, smyle)])
    unmark = cycle(rate=off * tip, per_cycle=[move(1, tip, eb1), form(1, smyle)])
    # Direct contact two: SMYLE on mobile AKAP450.
    dock = cycle(rate=association * tip * scaffold,
                 per_cycle=[move(1, tip, docked), spend(1, scaffold)], publish_extent=True)
    undock = cycle(rate=off * docked, per_cycle=[move(1, docked, tip), form(1, scaffold)])
    # Shared membership: CDK5RAP2 enters through AKAP450, not through SMYLE.
    join = cycle(rate=association * docked * partner,
                 per_cycle=[move(1, docked, whole), spend(1, partner)], publish_extent=True)
    leave = cycle(rate=off * whole, per_cycle=[move(1, whole, docked), form(1, partner)])


class SmyleNucleation(Component):
    source = (
        "PMID 29162697 reports that SMYLE links the complex to "
        "gamma-TuRC and that its loss lowers nucleation. Use fourteen "
        "gamma-tubulin equivalents per ring (PMID 38609661) and the "
        "l02_akap9 recruitment and release form. Keep the l05_brsk1 "
        "basal growth coefficient per gamma equivalent, with no CM1 "
        "activation multiplier, matching l12_cm_mmg and "
        "l01_cdk5rap2_akap9. Only alpha/beta dimers enter polymer; "
        "the ring and all four partners are retained and returned on "
        "release. Existing polymer shrinkage returns the dimers."
    )
    whole: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    dimers: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    recruit = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=recruit * whole * gamma / 14,
                 per_cycle=[move(1, whole, ring), spend(14, gamma)], publish_extent=True)
    shed = cycle(rate=off * ring, per_cycle=[move(1, ring, whole), form(14, gamma)])
    grow = flow(source=dimers, target=lattice,
                rate=capture.gain * 14 * ring * dimers, publish_total=True)


smyle, tip, docked, whole, ring = states = tuple(cell.stock(cytosol, name, U) for name in (
    "eb1_facing_smyle",
    "tip_eb1_smyle",
    "tip_eb1_smyle_akap450",
    "tip_eb1_smyle_akap450_cdk5rap2",
    "tip_eb1_smyle_akap450_cdk5rap2_gammaturc",
))
parts: tuple[Component, ...] = (
    # The complete complex is spent by two components, release and ring
    # loading, so it carries the one policy of this file. EB1, mobile
    # AKAP450, mobile CDK5RAP2 and gamma are policed by their owners
    # (l01_kif18b, l02_akap9, l12_cep72 and l12_lrrk1); none is added here.
    Access(pool=whole).named("l12b_smyle_complex_access"),
    SmyleAssembly(eb1=eb1, smyle=smyle, lattice=polymer, scaffold=akap450,
                  partner=cdk5rap2, tip=tip, docked=docked,
                  whole=whole).named("l12b_smyle_assembly"),
    SmyleNucleation(whole=whole, gamma=gamma, ring=ring, dimers=soluble,
                    lattice=polymer).named("l12b_smyle_nucleation"),
    synthesis(smyle, 0 * U / T,
              source="No PDE4DIP translation in the cell yet. Optional pulse of the "
                     "short EB1-binding isoform; supply stays zero unless a run sets it."),
    degradation(smyle, unpaired,
                source="Reuse the assumed 6 h unpaired-myomegalin half-life at 10 min per T "
                       "from l01b_pde4dip_akap9, so both cohorts move together if it is "
                       "replaced. Only free SMYLE is retired; assembled SMYLE is protected, "
                       "as PMID 25217626 found for the MMG8:AKAP450 pair."),
)
# Count one EB1, one SMYLE, one AKAP450 and one CDK5RAP2 across the
# bound states as each is added, and fourteen gamma per loaded ring.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

parts = (*parts, *shared_draws(smyle))
