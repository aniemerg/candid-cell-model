"""Surface HYAL2 recruits CHP1-loaded NHE1, and that sequestration is
what the rest of the cell sees.

R-HSA-2160884 (Reactome release 99, Hyaluronan degradation):
HA:HAR:HYAL2 binds SLC9A1:p-CHP:Ca2+. The event's own protein roles are
CHP1 Q99653, SLC9A1 P19634 and LYVE1 Q9Y5Y7 as both input and output,
so the recruited partner is the assembled, CHP1-bound exchanger rather
than a bare SLC9A1 chain. The free partner that becomes limiting is
therefore the CHP1-associated surface exchanger counted in l08_nhe1 as
`surface_nhe1_chp1_sites`. Every site drawn into the degradation complex
leaves l08_nhe1's SurfaceExchange, l08_nhe1's Akt Ser648 marking, the
RSK and ROCK2 routes and l12b_nhe1_chp1's cofactor release with one site
fewer, so sodium entry seen by the Na/K pump (l10_nak) and proton export
seen by MCT (l10_mct1) both fall while the complex is held.

Why NHE1 is in the complex at all: PMID 15090545 (Bourguignon 2004,
J Biol Chem 279:26991) showed CD44 association with NHE1 creating an
acidic pericellular microenvironment that activates HYAL2 and cathepsin
B. That work is in breast tumour cells, so only the sign of the pH
dependence is borrowed here, not any invasion phenotype or rate; this
module stays with ordinary surface hyaluronan turnover. PMID 17170110
(Harada and Takahashi 2007, J Biol Chem 282:5597) independently found
plasma-membrane HYAL2 to need acidic conditions and to be assisted by
CD44, which is the same dependence in a non-tumour setting. Consistent
with both, cleavage here is conditional on the outer proton pool that
NHE1 itself fills, and is near zero when that pool is empty.

Amounts and lifetimes. Primary human hepatocyte totals (PMID 35579278,
EV2 Tab3, estimated median of 3): CHP1 4.66e5 (row 8437) and SLC9A1
6.14e3 copies/cell (row 3711); CHP1 half-lives 56.264 and 55.069 h in
non-dividing hepatocytes (PMID 29449567, Data 2, row 869). Those are
measured, and l12b_nhe1_chp1 already uses them for the cofactor; they
set no U here and are not re-used to size a second pool. No copy number
or half-life for HYAL2 or for the surface HA receptor is in the supplied
record, so this module's HYAL2 and receptor amounts are assumed and
replaceable, chosen so neither is limiting against one NHE1 site.

Scope and unresolved items, kept deliberately: the phospho-CHP state of
the Reactome species is not resolved anywhere in this cell, so the
CHP1-associated sites of l08_nhe1 stand in for SLC9A1:p-CHP:Ca2+; the
two structural Ca2+ ions stay on CHP1 as in l12b_nhe1_chp1 and are not
debited. Akt-marked sites (`surface_nhe1_chp1_pser648`) are left out of
recruitment because no evidence places Ser648 phosphorylation inside the
degradation complex. HA receptor identity is left lumped: the event
lists LYVE1, the cited experiments use CD44, and the CD44 work in l04 is
message-level only, so attributing one surface receptor pool to one
spliced isoform would misstate it.

Implemented and parse-checked only. Not exercised in a run: no rate,
steady state or comparison below has been simulated.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l08_nhe1 as nhe
from runs.contributions.l01_has1 import repeats
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_mct1 import h_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ComplexAssembly(Component):
    source = (
        "R-HSA-2160884 input HA:HAR:HYAL2. Assembly of hyaluronan, its "
        "receptor and GPI-anchored HYAL2 is lumped into one step: the "
        "HA:HAR intermediate is not tracked, because the supplied record "
        "gives no order of addition and no affinity for either join. "
        "Assumed 1/(U U T) lumped assembly at unit partners, with the "
        "0.2/T dissociation borrowed from the HARE release rate of "
        "0.5/T in l11_stab2, slowed because a HYAL2-bearing raft complex "
        "is the longer-lived of the two. One tracked pericellular "
        "disaccharide equivalent stands for a whole bound chain, the "
        "convention l11_stab2 already uses; the rest of the polymer is "
        "implicit. Receptor and HYAL2 are retained, not consumed."
    )
    receptor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    dissociation = parameter(0.2 / T, nonnegative=True)
    join = cycle(
        rate=assembly * receptor * enzyme * chain,
        per_cycle=[spend(1, receptor), spend(1, enzyme), spend(1, chain), form(1, loaded)],
        publish_extent=True,
    )
    part = cycle(
        rate=dissociation * loaded,
        per_cycle=[spend(1, loaded), form(1, receptor), form(1, enzyme), form(1, chain)],
    )


class ExchangerRecruitment(Component):
    source = (
        "R-HSA-2160884 itself. Assumed 1/(U T) association and a 20 T "
        "mean residence (0.05/T release). The residence is chosen to be "
        "long against the 10 T surface lifetime of an NHE1 site in "
        "l08_nhe1 but short against the 100 T CHP1 residence in "
        "l12b_nhe1_chp1, so recruitment competes with exchange on the "
        "same timescale as site turnover rather than outliving it. No "
        "affinity for the CD44-NHE1 or HYAL2-NHE1 interface is reported "
        "in the cited abstracts, so this is the replaceable value. One "
        "exchanger per complex, the stoichiometry the event implies by "
        "listing SLC9A1 once."
    )
    loaded: Stock = reads_amount(U)
    exchanger: Stock = reads_amount(U)
    complex: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.05 / T, nonnegative=True)
    recruit = cycle(
        rate=association * loaded * exchanger,
        per_cycle=[spend(1, loaded), spend(1, exchanger), form(1, complex)],
        publish_extent=True,
    )
    part = cycle(
        rate=release * complex,
        per_cycle=[spend(1, complex), form(1, loaded), form(1, exchanger)],
    )


class AcidDependentCleavage(Component):
    source = (
        "R-HSA-2160916, HYAL2 cleaving high molecular weight HA to about "
        "20 kDa fragments, conditional on the acidic microenvironment of "
        "PMID 15090545 and on the acid requirement of PMID 17170110. The "
        "outer proton pool is read, not spent: NHE1 exchange in l08_nhe1 "
        "and l12b_nhe1_chp1 owns its movement, and protons are not "
        "consumed by glycosidic hydrolysis. Assumed half-maximal "
        "cleavage at 1 U outer protons, the same reference scale "
        "l08_nhe1 uses for its exchangeable proton pools; no pH to U "
        "mapping exists, so this is a scale choice and not a pKa. "
        "Assumed 0.5/T cleavage at saturating acid, half the HARE "
        "delivery rate of l11_stab2. Exchangeable H is not a pH "
        "measurement. The complex is retained: receptor, HYAL2 and the "
        "exchanger are all released, and only the bound chain is "
        "converted, so one fragment equivalent replaces one tracked "
        "disaccharide equivalent. Fragment length is not resolved."
    )
    complex: Stock = reads_amount(U)
    protons_out: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    exchanger: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    cleavage = parameter(0.5 / T, nonnegative=True)
    acid_scale = parameter(1 * U, nonnegative=True)
    cut = cycle(
        rate=cleavage * complex * protons_out / (protons_out + acid_scale),
        per_cycle=[
            spend(1, complex),
            form(1, receptor),
            form(1, enzyme),
            form(1, exchanger),
            form(1, fragments),
        ],
        publish_extent=True,
    )


hyal2 = cell.stock(cytosol, "surface_active_hyal2", U)
receptor = cell.stock(cytosol, "surface_free_ha_receptor", U)
loaded = cell.stock(cytosol, "ha_receptor_hyal2", U)
bound = cell.stock(cytosol, "ha_receptor_hyal2_nhe1", U)
fragments = cell.stock(cytosol, "pericellular_ha_20kda_fragments", U)
parts: tuple[Component, ...] = (
    ComplexAssembly(receptor=receptor, enzyme=hyal2, chain=repeats, loaded=loaded).named(
        "l06b_hyal2_complex_assembly"),
    ExchangerRecruitment(loaded=loaded, exchanger=nhe.active, complex=bound).named(
        "l06b_hyal2_nhe1_recruitment"),
    AcidDependentCleavage(complex=bound, protons_out=h_out, receptor=receptor, enzyme=hyal2,
                          exchanger=nhe.active, fragments=fragments).named(
        "l06b_hyal2_acid_cleavage"),
    # Assembly and retirement both draw on each pool declared here, and both
    # arms of the recruitment pair draw on the loaded complex, so each new
    # pool carries one ceiling. nhe.active keeps the policy l08_nhe1
    # publishes, and repeats keeps the one its owner l01_has1 publishes;
    # neither gets a second here.
    Access(pool=hyal2).named("l06b_surface_active_hyal2_access"),
    Access(pool=receptor).named("l06b_surface_free_ha_receptor_access"),
    Access(pool=loaded).named("l06b_ha_receptor_hyal2_access"),
    Access(pool=bound).named("l06b_ha_receptor_hyal2_nhe1_access"),
    # No Translation makes HYAL2 or the HA receptor anywhere in this cell,
    # so effective supply and first-order loss stand in for transcription,
    # translation, GPI anchoring and delivery to the raft. Both are assumed.
    synthesis(hyal2, 0.1 * U / T,
              source="Assume delivery balancing loss at 1 U surface HYAL2. No HYAL2 "
                     "copy number is in the supplied record."),
    degradation(hyal2, 0.1 / T,
                source="Borrow the 10 T effective surface lifetime l01_has1 uses for "
                       "HAS1 and l08_nhe1 for an NHE1 site. No HYAL2 half-life measured."),
    synthesis(receptor, 0.2 * U / T,
              source="Assume delivery balancing loss at 2 U free receptor, twice surface "
                     "HYAL2, so the enzyme and not the receptor limits assembly."),
    degradation(receptor, 0.1 / T,
                source="Borrow the same 10 T effective surface lifetime. Receptor "
                       "identity is lumped, so no isoform half-life is claimed."),
)
# Compare NHE1-driven sodium entry and proton export with pericellular HA
# present and absent at matched NHE1 pulses, and the same with the outer
# proton pool held empty. With no acid the complex accumulates and holds
# exchangers without turning over chains; with acid it cycles and returns
# them. Starting amounts: no complex and no fragments, HYAL2 and receptor
# at their assumed balance points above, so a run starts with the surface
# machinery present and the substrate supplied by HAS1, HAS2 or HAS3.
start: dict[Stock, Quantity] = {
    hyal2: 1 * U, receptor: 2 * U, loaded: 0 * U, bound: 0 * U, fragments: 0 * U,
}
