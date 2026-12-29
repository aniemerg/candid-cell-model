"""R-HSA-9858238. Use ALX3 O95076 as identified by the physical
entity. PMID 27806375 supports repression of Mitf in striped mouse.
Transfer the direction to an optional human melanocyte cohort.
Assume one blocking footprint per MITF-M promoter. At matched open
chromatin vary ALX3 supply and follow new MITF dimers and PMEL RNA.
Count one ALX3 per occluded site, two new chains per nuclear dimer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l05_mitf as m
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class AlxBinding(m.PmelBinding):
    source = "Borrow MITF 1/(U T) binding and 0.5/T departure. Binding excludes transcription."


class MitfExpression(Component):
    source = (
        "Borrow PMEL 1 T RNA export and 0.001 U gene footprint. "
        "Lump nuclear import and pairing into 1/T monomer depletion at 1 U."
    )
    transcript: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    export = flow(source=transcript, target=message, rate=transit * transcript)
    assemble = cycle(rate=pairing * chain * chain, per_cycle=[spend(2, chain), form(1, dimer)], publish_extent=True)


factor, available, bound, rna = (cell.stock(nucleus, name, U) for name in (
    "free_alx3", "mitf_m_permissive_promoter", "mitf_m_alx3_promoter", "mitf_m_rna",
))
message, inactive, engaged, chain = (cell.stock(cytosol, name, U) for name in (
    "mitf_m_mrna", "mitf_m_short_tail", "mitf_m_ribosomes", "new_mitf_m",
))
parts: tuple[Component, ...] = (
    AlxBinding(factor=factor, vacant=available, bound=bound),
    Access(pool=factor).named("alx3_access"),
    synthesis(factor, 0 * U / T, source="Optional nuclear ALX3 arrival."),
    degradation(factor, 0.1 / T, source="Match free MITF lifetime."),
    m.PmelOutput(bound=available, opened=m.ac.opened, closed=m.ac.closed, productive=m.ac.productive,
                 actb=m.tx.actb_available, aldh2=m.tx.aldh2_available, rna=rna).named("mitf_m_output"),
    MitfExpression(transcript=rna, message=message, chain=chain, dimer=m.free),
    m.tr.MessageDecay(message=message, inactive=inactive).named("mitf_m_decay"),
    m.tr.Translation(message=message, free=m.tr.free, engaged=engaged, product=chain).named("translate_mitf_m"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, available, bound, rna, message, inactive, engaged, chain)}
