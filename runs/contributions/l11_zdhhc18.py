"""A PKA-dependent detour for internal ADRB2 before renewed Gs access.

Count internal, acylated and surface (including GRK states) together.
One extra palmitate per detouring receptor until APT1 releases it.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l11_abhd17a import transferase as dhhc9
from runs.contributions.l11_zdhhc22 import apt1
from runs.contributions.l12_adrb2 import internal, surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GolgiDetour(Component):
    source = (
        "Q9NUE0 RHEA:36683. PMID 27481942 stimulated human beta2AR, "
        "PKA-dependent C265 modification by DHHC9/14/18 and surface APT1 removal. "
        "Q8IZN3 DHHC14 and shared DHHC9-GCP16 assumed equally effective per U. Under stimulation use active PKA as proxy for "
        "previously phosphorylated fraction, phosphorylation costs outside boundary. "
        "Assume rapid Golgi access, return and water supply, with Gs access "
        "restored after hydrolysis. Borrow ADRB2 recycling scale and assume "
        "twice that for removal at unit inputs. Ceiling allows both routes."
    )
    writer: Stock = reads_amount(U)
    writer14: Stock = reads_amount(U)
    writer9: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    endosome: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    limit = parameter(1 / T, nonnegative=True)
    allocation = share(endosome, capacity=limit * endosome, grant=proportional)
    half = parameter(1 * U, within=(0.001, 1000))
    add = parameter(0.5 / (U * U * T), nonnegative=True)
    remove = parameter(1 / (U * T), nonnegative=True)
    _capacity = add * (writer + writer14 + writer9)
    label = cycle(rate=_capacity * donor * endosome * kinase / (half + kinase),
                  per_cycle=[move(1, endosome, modified), move(1, donor, carrier)], publish_extent=True)
    restore = cycle(rate=remove * reader * modified,
                    per_cycle=[move(1, modified, membrane), form(1, acid)], publish_extent=True)


dhhc14 = cell.stock(cytosol, "golgi_active_zdhhc14", U)
active = cell.stock(cytosol, "golgi_active_zdhhc18", U)
acylated = cell.stock(cytosol, "adrb2_c265_palmitoylated", U)
parts: tuple[Component, ...] = (
    GolgiDetour(writer=active, writer14=dhhc14, writer9=dhhc9, reader=apt1, kinase=pka, endosome=internal, modified=acylated,
                membrane=surface, donor=acyl_c, carrier=coa, acid=palmitate),
    synthesis(dhhc14, 0 * U / T, source="Pulse the Golgi-accessible fraction, excluding ER-resident protein."),
    degradation(dhhc14, 0.1 / T, source="Borrow DHHC9 active lifetime of 10 T."),
    synthesis(active, 0 * U / T, source="Optional stimulated cohort with APT1 present."),
    degradation(active, 0.1 / T, source="Assume 10 T active lifetime as for DHHC9."),
)
start: dict[Stock, Quantity] = {dhhc14: 0 * U, active: 0 * U, acylated: 0 * U}
