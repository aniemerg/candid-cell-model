"""Optional unmodified ER ARSI pulse upstream of secretion.

Compare phenol release and ERdj5 access to glutathione with maturation
off, omitting preactivated ARSI inputs. Each precursor becomes one
mature ARSI and releases one sulfur equivalent. GSH + twice GSSG is
unchanged by activation. Index ER pools as in l02_erp18.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_erp18 import gsh, gssg
from runs.contributions.l02_selenbp1 import sulfur
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l11_arsi import er
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SulfataseActivation(Component):
    source = (
        "Q8NBK3 RHEA:51152. PMID 25931126 recombinant copper-loaded "
        "human core FGE with a short sulfatase peptide in vitro, "
        "Km 0.34 micromolar and kcat 6.06/min. Use saturation only. "
        "Full ER ARSI affinity and U/T conversion unknown. PMID 19262745 "
        "supports dependence of ARSI activity on SUMF1. Assume 1 U "
        "precursor midpoint, 1/T maximum per site at 2 U GSH and "
        "1 U oxygen, using ER GSH as the two generic thiol equivalents. "
        "Assume rapid oxygen and sulfide exchange, buffered water and pH."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    sulfide: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * U * T), nonnegative=True)
    activate = cycle(
        rate=activity * enzyme * reduced * reduced * oxygen * precursor / (precursor + 1 * U),
        per_cycle=[move(1, precursor, mature), spend(2, reduced), form(1, oxidized),
                   spend(1, oxygen), form(1, sulfide)], publish_extent=True,
    )


enzyme = cell.stock(cytosol, "er_copper_loaded_sumf1", U)
precursor = cell.stock(cytosol, "er_unmodified_arsi", U)
route = SulfataseActivation(enzyme=enzyme, precursor=precursor, mature=er, reduced=gsh,
                           oxidized=gssg, oxygen=oxygen, sulfide=sulfur)
supply = synthesis(enzyme, 0.1 * U / T, source="Assume steady ER supply including copper loading.")
loss = degradation(enzyme, 0.1 / T, source="Borrow illustrative 10 T lifetime from ARSI.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, precursor: 0 * U}
