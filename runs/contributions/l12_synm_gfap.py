"""UPB-O15061-P14136. Synemin rides GFAP filaments but needs vimentin to stay.

The UniProt P14136 subunit note pairs GFAP with SYNM. Its cited record
PMID 12058025 concerns the GFAP epsilon and presenilin contact and says
nothing about synemin. The synemin evidence is Jing et al. 2007
(PMID 17356066, J Cell Sci 120:1267; mouse astrocytes, purified proteins
and transfected cells): synemin binds GFAP filaments as an associated
protein, not as a polymerization partner. It joins vimentin and mixed
vimentin/GFAP networks, not GFAP-only networks. Without vimentin the
protein is undetectable at unchanged mRNA. Without GFAP it is unchanged.

Conditional reactive-astrocyte input, off in the default cell. Unpartnered
synemin is lost. A GFAP contact holds it briefly and returns it to the same
soluble pool, so GFAP delays the loss without preventing it. Vimentin
segments maturing in l12_vim take it up and keep it. Compare retained
synemin with and without soluble vimentin at matched assembled GFAP.

Not modeled: partners of filament-held synemin (PP2A, alpha-actinin,
vinculin outside the desmin case in l01_synm). Unknown here, not zero.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_gfap import polymer
from runs.contributions.l12_vim import tetramers
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlialSynemin(Component):
    source = (
        "PMID 17356066, qualitative. All rates are assumed on the "
        "illustrative U, T scale. Borrow the glial contact capture of "
        "1/(U T) from l01_gfap_plec. Assume a 0.5 T residence on GFAP "
        "because GFAP-only networks did not retain transfected synemin. "
        "One GFAP subunit equivalent is held per bound synemin and is "
        "unavailable for departure or plectin capture meanwhile. This is "
        "a counting convention, with no claim of filament stabilization."
    )
    soluble: Stock = reads_amount(U)
    filament: Stock = reads_amount(U)
    decorated: Stock = reads_amount(U)
    vimentin: Stock = reads_amount(U)
    integrated: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(soluble, capacity=limit * soluble, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    # Keep equal to MesenchymalLinkage.assembly in l12_vim. That component
    # owns vimentin use: ten tetramers per matured segment. Here a maturing
    # segment carries at most one synemin, about one per forty chains.
    # Substoichiometric incorporation and half-occupancy at 1 U are
    # assumed. No synemin to vimentin ratio was taken from a measurement.
    assembly = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=capture * soluble * filament,
                 per_cycle=[move(1, filament, decorated), spend(1, soluble)])
    undock = cycle(rate=off * decorated,
                   per_cycle=[move(1, decorated, filament), form(1, soluble)])
    integrate = cycle(rate=assembly * (vimentin / 10) * soluble / (1 * U + soluble),
                      per_cycle=[move(1, soluble, integrated)], publish_extent=True)


soluble = cell.stock(cytosol, "soluble_synemin", U)
decorated = cell.stock(cytosol, "gfap_associated_synemin", U)
integrated = cell.stock(cytosol, "vimentin_integrated_synemin", U)
parts: tuple[Component, ...] = (
    GlialSynemin(soluble=soluble, filament=polymer, decorated=decorated,
                 vimentin=tetramers, integrated=integrated).named("l12_synm_gfap_partition"),
    synthesis(soluble, 0 * U / T,
              source="Conditional supply in reactive astrocytes (PMID 17356066). Off by default."),
    degradation(soluble, 0.5 / T,
                source="Assumed 2 T lifetime of unpartnered synemin. Loss without vimentin "
                       "is reported (PMID 17356066). Its rate is not measured."),
)
# Decorated counts one synemin and one GFAP subunit. Integrated counts
# synemin only. Its vimentin is counted by l12_vim.
start: dict[Stock, Quantity] = {soluble: 0 * U, decorated: 0 * U, integrated: 0 * U}
