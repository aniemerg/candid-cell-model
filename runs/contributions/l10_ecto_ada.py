"""MAR08473. Compare CNT2 delivery to PNP and ADA2 access to
adenosine as adenosine competes with a finite deoxyadenosine pulse.
One nucleoside retained per reaction. One nitrogen enters the common
external ammonium pool, using one proton with water buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_gip import enzyme as cd26
from runs.contributions.l08_cnt2 import di_out
from runs.contributions.l09_ada2 import adenosine, outside, h_out, ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ExternalAdenosineDeamination(Component):
    source = (
        "P00813 RHEA:28191. PMID 14630704 CD26-associated human ecto-ADA. "
        "Count the surface-supported fraction of external zinc-loaded ADA1 "
        "with 1 U CD26 midpoint. Assume trace occupancy and no inhibition "
        "of CD26 peptide cleavage. Borrow l10_ada1 equal 0.037 U nucleoside "
        "midpoints and 1/T turnover at 1 U accessible proton equivalents."
    )
    sites: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ribo: Stock = reads_amount(U)
    deoxy: Stock = reads_amount(U)
    inosine: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    proton: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    _rate = activity * sites * proton * receptor / (1 * U + receptor) / (0.037 * U + ribo + deoxy)
    convert = cycle(rate=_rate * deoxy,
                    per_cycle=[move(1, deoxy, di), spend(1, proton), form(1, nitrogen)],
                    publish_extent=True)
    compete = cycle(rate=_rate * ribo,
                    per_cycle=[move(1, ribo, inosine), spend(1, proton), form(1, nitrogen)],
                    publish_extent=True)


enzyme = cell.stock(cytosol, "external_ada1", U)
da_out = cell.stock(cytosol, "outside_deoxyadenosine", U)
route = ExternalAdenosineDeamination(sites=enzyme, receptor=cd26, ribo=adenosine, deoxy=da_out,
                                     inosine=outside, di=di_out, proton=h_out, nitrogen=ammonium)
parts: tuple[Component, ...] = (
    route,
    synthesis(enzyme, 0 * U / T, source="Optional delivery of extracellular ADA1 only."),
    degradation(enzyme, 0.05 / T, source="Borrow ADA2 20 T extracellular lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, da_out: 0 * U}
