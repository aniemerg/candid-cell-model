"""The ERBB4 intracellular fragment with ligand-bound ESR1 renews ERBB4.

R-HSA-9612672, with R-HSA-1251992, R-HSA-1251997 and R-HSA-1254386
for the fragment it needs. PMID 16912174 (T47D breast tumor cells;
siRNA, ChIP and reporter assays) found estrogen-dependent nuclear
entry of the processed intracellular domain, which required
ligand-bound ER alpha, and binding of both to an estrogen response
half-site over AP-1 elements in the ERBB4 promoter. ERBB4 itself
was estrogen-inducible. No rate, fold change or stoichiometry is
taken from it. Apply only in an estrogen-responsive epithelial
context. Promoter weight and every rate are borrowed or assumed.

The cell had no fragment. Phosphorylated NRG1- or NRG3-bound ERBB4
was held without a fate. Assume that cohort is the cleavable JM-a
isoform. Surface ADAM17 sheds the ectodomain with its ligand and
leaves an m80 stub. The existing APH1A gamma-secretase releases
s80 from the stub. Both enzymes are retained. s80 joins a nuclear
estradiol-activated ESR1 dimer in one lumped association and entry
step, as the paper ties entry to liganded receptor. Other s80
partners (STAT5A, YAP1, TAB2:NCOR1, WWOX) are not included.

Compare neuregulin input with and without active ESR1 dimers. The
dimer is the limiting partner once s80 accumulates, so TFF1
occupancy sees less of it. Follow ERBB4 message, ribosome use and
new surface receptor, which closes a positive loop through further
ligand contact. Translation lumps ER insertion and delivery. Count
one stub, one remnant and one s80 per shed chain, and one s80 with
one dimer per complex, on or off the template. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_nrg1 as one, l12_nrg3 as three, transcription as tx, translation as tr
from runs.contributions.l04_esr1 import esr1
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_aph1a import enzyme as secretase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class EctodomainShedding(Component):
    source = "R-HSA-1251992. Assume 1/(U T) at unit surface ADAM17, water buffered, enzyme retained."
    protease: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    shed: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=k * protease * marked,
                per_cycle=[move(1, marked, stub), form(1, shed)], publish_extent=True)


class FragmentRelease(Component):
    source = "R-HSA-1251997. Borrow the 1/(U T) APH1A secretase cleavage used for the NOTCH1 stub."
    protease: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=k * protease * stub,
                per_cycle=[spend(1, stub), form(1, remnant), form(1, fragment)], publish_extent=True)


class ReceptorEntry(NucleosomeContact):
    source = (
        "R-HSA-1254386, PMID 16912174. Assume 1/(U T) association with the "
        "liganded dimer, nuclear entry included, and 2 T residence."
    )


class Erbb4Site(PromoterBinding):
    source = "PMID 16912174 ChIP. Borrow open chromatin gating, 1 T association and 2 T residence."


class Erbb4Output(MNTTemplate):
    source = "PMID 16912174 for direction only. Borrow the small Pol II completion share and rapid export."


stub, remnant, shed, s80, message, inactive, engaged = cyt = tuple(cell.stock(cytosol, key, U) for key in (
    "erbb4_m80_stub", "erbb4_membrane_remnant", "shed_erbb4_ectodomain", "cytosolic_erbb4_s80",
    "erbb4_mrna", "erbb4_inactive_mrna", "erbb4_ribosomes",
))
pair, site, occupied = nuc = tuple(cell.stock(nucleus, key, U) for key in (
    "erbb4_s80_esr1_dimer", "erbb4_promoter_ere", "erbb4_promoter_s80_esr1",
))
parts: tuple[Component, ...] = (
    *(EctodomainShedding(protease=one.enzyme, marked=marked, stub=stub,
                         shed=shed).named("l07_erbb4_shedding_" + label)
      for label, marked in (("nrg1", one.marked), ("nrg3", three.marked))),
    FragmentRelease(protease=secretase, stub=stub, remnant=remnant,
                    fragment=s80).named("l07_erbb4_s80_release"),
    degradation(s80, 0.1 / T, source="Assume 10 T free cytosolic lifetime of the fragment."),
    RemodelerAccess(pool=s80).named("l07_erbb4_s80_access"),
    ReceptorEntry(reader=s80, free=esr1, bound=pair).named("l07_erbb4_s80_esr1_contact"),
    RemodelerAccess(pool=pair).named("l07_erbb4_s80_esr1_access"),
    Erbb4Site(free=pair, vacant=site, bound=occupied, opened=ac.opened,
              closed=ac.closed).named("l07_erbb4_promoter_contact"),
    Erbb4Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=message).named("l07_erbb4_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_erbb4_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=three.receptor).named("l07_translate_erbb4"),
)
# Borrow the 0.001 U template weight of other single promoters.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*cyt, *nuc)}
start[site] = 0.001 * U
