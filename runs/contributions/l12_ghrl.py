"""PMID 17050541, mouse stomach PC1/3 processing and independent
acylation. Extrapolate to human gastric endocrine granules downstream
of MBOAT4. Reuse the trans-Golgi PC1 stock for enzyme reaching granules.
Vary octanoyl donor at equal precursor and follow acyl release and
Gq recruitment in a separate recipient at the extracellular boundary.
No autocrine assumption. Stop unmodified product outside.

Count one N-terminal hormone and one residual segment per cleavage.
Track octanoyl groups through the acyl granule, external peptide and
both ligand-bearing GHSR states. Omit deacylation in this short pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l02_mboat4 import plain, acyl
from runs.contributions.l02_trh import pc1
from runs.contributions.l12_ghsr import peptide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GastricProcessing(Component):
    source = (
        "Assume equal PC1/3 affinity of both forms, dilute other substrates, "
        "water buffered. Borrow TRH 1 U half-scale and 1/T turnover plus "
        "proGIP mean 2 T residence before release."
    )
    enzyme: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    des: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    secretion = parameter(0.5 / T, nonnegative=True)
    _rate = turnover * enzyme / (half + plain + acyl)
    cut_plain = cycle(rate=_rate * plain, per_cycle=[move(1, plain, des), form(1, remnant)])
    cut_acyl = cycle(rate=_rate * acyl, per_cycle=[move(1, acyl, mature), form(1, remnant)])
    release_plain = flow(source=des, target=outside, rate=secretion * des, publish_total=True)
    release_acyl = flow(source=mature, target=ligand, rate=secretion * mature, publish_total=True)


des, mature, remnant, outside = states = tuple(cell.stock(cytosol, name, U) for name in (
    "granule_desacyl_ghrelin", "granule_octanoyl_ghrelin", "proghrelin_c_fragment", "outside_desacyl_ghrelin",
))
parts: tuple[Component, ...] = (
    GastricProcessing(enzyme=pc1, plain=plain[-1], acyl=acyl[-1], des=des, mature=mature,
                      remnant=remnant, outside=outside, ligand=peptide),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
