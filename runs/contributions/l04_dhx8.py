"""From DHX38 ligation to product release and intron-lariat spliceosome.

Human P and ILS structures (doi:10.1038/s41422-019-0143-x) support
Prp22-dependent release of ligated exons while the intron is retained.
The upstream units are junction opportunities. Count one released
junction and one ILS opportunity per release. Add each separately to
unreleased P for the corresponding exon or intron balance. Do not
make another ACTB or ALDH2 RNA, EJC, U5 or U6. Spliceosomal particles
already return through l04_u46. DHX8 recycles immediately upon release.
R-HSA-9770847. Resolve one DHX8 on the ligated P population from
the human P structure above. Assume 0.5 T for encounter at 1 U
free enzyme followed by 0.5 T for release at 1 U ATP. Count held
in SLU7, junction, intron and DHX8 totals. Only free helicase turns
over. Compare 0.1 and 1 U ATP at fixed P input for ILS supply.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, proportional, reads_amount, reads_flow, share, spend
from runs.contributions import l10_exchange as energy, l10_nak as ions, l12_dhx38 as prior
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class SecondStepCapture(Component):
    source = (
        "R-HSA-9770236, doi:10.1038/s41422-019-0143-x. Human P " 
        "contains SLU7. Assume a SLU7-dependent cohort, rapid final " 
        "docking and one SLU7 retained per ligated P until DHX8 exit. " 
        "Borrow the original ligation delay at unit SLU7 and assume 2/T " 
        "access. Compare 0.1 and 1 U DHX8 for free SLU7, upstream C* " 
        "accumulation and released junctions. Free plus P is fixed."
    )
    direct: Flow = reads_flow(U / T)
    competent: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(competent, capacity=ceiling * competent, grant=proportional)
    redirect = control(target=direct, replace=0 * direct.baseline)
    ligate = cycle(
        rate=prior.processing.ligation * competent * factor / (1 * U),
        per_cycle=[spend(1, competent), spend(1, factor), form(1, product)],
        publish_extent=True,
    )


class JunctionRelease(Component):
    source = (
        "Q14562 RHEA:13065. Assume one effective ATP hydrolysis per "
        "release, fast nuclear nucleotide exchange and 1 T for release "
        "at unit ATP and enzyme as in DHX38. Ignore water and protons."
    )
    enzyme: Stock = reads_amount(U)
    ligated: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    lariat: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    encounter = parameter(2 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    reserve = cycle(rate=encounter * ligated * enzyme,
                    per_cycle=[spend(1, ligated), spend(1, enzyme), form(1, held)])
    release = cycle(
        rate=activity * held * atp,
        per_cycle=[spend(1, held), form(1, enzyme), spend(1, atp), form(1, junction),
                   form(1, lariat), form(1, factor), form(1, adp), form(1, phosphate)],
        publish_extent=True,
    )


slu7 = cell.stock(nucleus, "free_slu7", U)
active = cell.stock(nucleus, "active_dhx8", U)
held = cell.stock(nucleus, "major_p_slu7_dhx8", U)
released = cell.stock(nucleus, "released_major_junctions", U)
ils = cell.stock(nucleus, "major_ils_opportunities", U)
# DHX8 (UniProt Q14562, RHEA:13065) supplies the nucleus pool read by JunctionRelease.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "DHX8", active, 0.1 * U / T,
    source='Assume DHX38-like nuclear delivery.',
    route="nuclear", existing_message=True,
)
parts: tuple[Component, ...] = (
    SecondStepCapture(direct=prior.processing.ligate, competent=prior.second,
                      factor=slu7, product=prior.ligated),
    JunctionRelease(enzyme=active, factor=slu7, held=held, ligated=prior.ligated, junction=released, lariat=ils,
                    atp=energy.atp_c, adp=energy.adp_c, phosphate=ions.phosphate_c),
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Borrow 10 T DHX38 lifetime."),
)
start: dict[Stock, Quantity] = {held: 0 * U, slu7: 1 * U, active: 1 * U, released: 0 * U, ils: 0 * U}
start.update(expression_birth.start)
