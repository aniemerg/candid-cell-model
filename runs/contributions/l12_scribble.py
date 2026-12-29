"""CPX-6186 epithelial context. All three (0) multiplicities are unresolved.

PMID 24513855, Dlg4 GK domain structures with phosphorylated Lgl2
peptides: restrict the input to binding-competent phospho-LLGL2.
PMC3549499, embryonic mouse lung, supports junctional Scrib localization.
Neither establishes a constitutive human trimer. Use matching scaffold
equivalents, tracking joint residence rather than a ternary molecular bond.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DlgPairing(Component):
    source = "Assume equilibration on a 1 T scale at 1 U with apparent Kd 0.5 U."
    dlg: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pair = cycle(rate=bind * dlg * competent,
                 per_cycle=[spend(1, dlg), spend(1, competent), form(1, mobile)])
    separate = cycle(rate=release * mobile,
                     per_cycle=[spend(1, mobile), form(1, dlg), form(1, competent)])


class JunctionAssembly(Component):
    source = (
        "CPX-6186 Description. Assume existing polymer scales junctional access, "
        "with 1 T assembly and 4 T residence at unit inputs. Access does not "
        "consume actin. Limit combined pair turnover to 2 per T illustratively."
    )
    tracks: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(mobile, capacity=ceiling * mobile, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    localize = cycle(rate=capture * tracks * mobile * scaffold,
                     per_cycle=[spend(1, mobile), spend(1, scaffold), form(1, anchored)])
    return_pair = cycle(rate=release * anchored,
                        per_cycle=[spend(1, anchored), form(1, mobile), form(1, scaffold)])


dlg4 = cell.stock(cytosol, "dlg4", U)
phospho_llgl2 = cell.stock(cytosol, "phospho_llgl2", U)
scrib = cell.stock(cytosol, "scrib_mobile", U)
mobile = cell.stock(cytosol, "dlg4_phospho_llgl2", U)
junction = cell.stock(cytosol, "cpx6186_junction", U)
pairing = DlgPairing(dlg=dlg4, competent=phospho_llgl2, mobile=mobile)
assembly = JunctionAssembly(tracks=filament, mobile=mobile, scaffold=scrib, anchored=junction)
parts: tuple[Component, ...] = (pairing, assembly)
# Illustrative preloaded partners. Pairing and junction recruitment start at t=0.
start: dict[Stock, Quantity] = {
    dlg4: 1 * U, phospho_llgl2: 1 * U, scrib: 1 * U, mobile: 0 * U, junction: 0 * U,
}
