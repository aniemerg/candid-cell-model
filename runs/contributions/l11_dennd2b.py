"""Compare equal free EGFR pulses with or without short intersectin at
fixed DENND2B. Follow surface plus internal unliganded receptor before
ligand arrives, then EGF capture. Count the scaffold with both partners
and the empty Rab13 complex with DENND2B. No stimulated sorting here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_egf import surface
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rab13 import gef
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class BasalRecycling(Component):
    source = (
        "P78524 PMID 29030480 short intersectin and DENND2B association "
        "promotes basal EGFR return. Assume one-to-one recruitment from "
        "the cortical GEF pool to recycling membranes excludes simultaneous "
        "Rab13 engagement. Effective sorting lumps downstream machinery, "
        "no specific Rab assigned. Omit EGF-induced scaffold disruption, "
        "restrict to pre-stimulation and initial ligand capture. Illustrative "
        "1 T scaffold exchange at 1 U, slower constitutive traffic (10 T), "
        "double basal return at 1 U complex. Locations encoded by state."
    )
    receptor: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    uptake = parameter(0.1 / T, nonnegative=True)
    basal = parameter(0.1 / T, nonnegative=True)
    assisted = parameter(0.1 / (U * T), nonnegative=True)
    recruit = cycle(rate=on * short * available,
                    per_cycle=[move(1, available, recruited), spend(1, short)])
    release = cycle(rate=off * recruited,
                    per_cycle=[move(1, recruited, available), form(1, short)])
    inward = flow(source=receptor, target=internal, rate=uptake * receptor)
    outward = flow(source=internal, target=receptor,
                   rate=(basal + assisted * recruited) * internal, publish_total=True)


short = cell.stock(cytosol, "available_itsn1_short", U)
complex_pool = cell.stock(cytosol, "recycling_itsn1_short_dennd2b", U)
internal = cell.stock(cytosol, "unliganded_endosomal_egfr", U)
parts: tuple[Component, ...] = (
    Access(pool=surface).named("unliganded_surface_egfr_access"),
    Access(pool=short).named("itsn1_short_access"),
    BasalRecycling(receptor=surface, internal=internal, short=short, available=gef, recruited=complex_pool),
    synthesis(short, 0 * U / T, source="Optional short isoform pulse."),
    degradation(short, 0.1 / T, source="Assume free lifetime as for DENND2B."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (short, complex_pool, internal)}
