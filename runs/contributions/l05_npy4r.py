"""PMID 7493937 cloned human Y4 binding Ki 9.9 nM NPY versus
1.44 nM PYY. Use only the ratio, assuming the same extracellular
volume, similar off rates and simple competition. Model a brief
intact NPY pulse at a Y4-positive boundary. Exclude Y1 and further NPY processing during this window.

Compare free PYY available to DPP4 and summed Gi2 exchange. Count
each ligand in its own occupied state and both complexes in receptor
totals. Binding measurements do not establish relative efficacy.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_ppy import outside
from runs.contributions.l06_npy4r import free, active, resting, gtp, gdp
from runs.contributions.l06_spx import SpexinSignal
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NpyY4(SpexinSignal):
    source = (
        "P50391. Borrow l06_npy4r Gi2 coupling of 1/T at unit GTP and "
        "Gi2-GDP and 1 T residence. Scale the PYY 1/(U T) association "
        "by inverse relative Ki. Equal efficacy per occupied receptor assumed."
    )


class PancreaticDispersion(Component):
    source = (
        "P01298. Assume 1 T dispersal of a secreted granule load into "
        "four accessible peptide units. This replaceable scale distinguishes "
        "bulk loads from ligand U without a molecules-per-granule estimate. "
        "Count four units per remaining load plus free and receptor-bound PP."
    )
    loads: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    rate = parameter(1 / T, nonnegative=True)
    disperse = cycle(rate=rate * loads, per_cycle=[spend(1, loads), form(4, peptide)],
                     publish_extent=True)


class PancreaticY4(SpexinSignal):
    source = (
        "PMID 35507650 human PP:Y4:Gi1. Use shared Gi2 as surrogate. "
        "PMID 7493937 PP Ki 13.8 pM versus PYY 1.44 nM. Assign this "
        "relative preference to slower dissociation at equal 1/(U T) "
        "capture, not a measured residence time. Assume equal exchange. "
        "Supply dispersed ligand directly in Y4-positive recipient scenarios. "
        "Use secretion and receptor together only for conditional coexpression."
    )


peptide = cell.stock(cytosol, "outside_mature_ppy", U)
occupied = cell.stock(cytosol, "ppy_bound_npy4r", U)
npy = cell.stock(cytosol, "outside_npy_1_36", U)
bound = cell.stock(cytosol, "npy_1_36_bound_npy4r", U)
parts: tuple[Component, ...] = (
    PancreaticDispersion(loads=outside, peptide=peptide),
    PancreaticY4(ligand=peptide, receptor=free, complex_=occupied, inactive=resting,
                 switched=active, donor=gtp, displaced=gdp, off_rate=(0.0138 / 1.44) / T),
    Access(pool=free).named("y4_ligand_choice"),
    NpyY4(ligand=npy, receptor=free, complex_=bound, inactive=resting,
          switched=active, donor=gtp, displaced=gdp, on_rate=(1.44 / 9.9) / (U * T)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (npy, bound, peptide, occupied)}
