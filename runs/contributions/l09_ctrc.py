"""Q99895. PMID 21098023 human pancreatic carboxypeptidase assays
show nearly tenfold higher CPA2 activity after chymotrypsin C acts
on the retained propeptide. Start with a separate trypsin-processed
cohort in the digestive lumen. Keep direct mature CPA2 input under
l06_cpa2. Both cohorts release tripeptides to PEPT1 and Phe or Trp
to shared transporters. No extension to other zymogens.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_cpa2 import AromaticDigestion, active, phe_food, trp_food, outside, phenylalanine, trp_o
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CpaRelease(Component):
    source = (
        "Assume 1/(U T) effective propeptide processing on the "
        "digestive timescale, water buffered. Count one propeptide "
        "fragment set per conversion, no amino acid yield inferred."
    )
    enzyme: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    remnants: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    release = cycle(rate=activity * enzyme * partial,
                    per_cycle=[move(1, partial, mature), form(1, remnants)], publish_extent=True)


enzyme, partial, remnants = (
    cell.stock(cytosol, name, U) for name in (
        "luminal_active_ctrc", "luminal_cpa2_propeptide_complex", "cpa2_propeptide_fragment_sets",
    )
)
parts: tuple[Component, ...] = (
    CpaRelease(enzyme=enzyme, partial=partial, mature=active, remnants=remnants),
    # Borrow the activity ratio only. Keep l06_cpa2 apparent substrate midpoints.
    AromaticDigestion(enzyme=partial, phe_cargo=phe_food, trp_cargo=trp_food, peptide=outside,
                      phe=phenylalanine, trp=trp_o, turnover=0.2 / T).named("partial_cpa2_digestion"),
    Access(pool=phe_food).named("cpa2_phe_access"),
    Access(pool=trp_food).named("cpa2_trp_access"),
    Access(pool=partial).named("partial_cpa2_access"),
    synthesis(enzyme, 0 * U / T, source="Optional luminal active CTRC pulse."),
    *(degradation(s, 0.05 / T, source="Borrow mature CPA2 20 T lifetime.") for s in (enzyme, partial)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, partial, remnants)}
