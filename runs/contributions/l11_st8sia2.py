"""NCAM polysialylation draws on the existing Golgi CMP-Neu5Ac pool.

Compare competing ST8SIA3 product and SLC35A1 return with or without
primed NCAM. Every incorporated residue regenerates one CMP. The
number of chain termini stays constant during elongation. Residue
total divided by termini gives mean added length for a nonempty pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock, cmp
from runs.contributions.l06_st6galnac2 import donor
from runs.protein_turnover import synthesis, degradation


class NcamElongation(Component):
    source = (
        "Q92186 RHEA:77367. PMID 12791681 COS-1 expression, NCAM Ig5 "
        "plus FN1 supports recognition by ST8Sia II. Supply competent "
        "NCAM bearing a sialylated terminus. Assume one accessible tip "
        "per chain, replaced immediately after each transfer. Ignore "
        "length dependence and exit during the Golgi pulse. Borrow "
        "ST8SIA3 1/T turnover at unit donor and tip amounts. H+ buffered."
    )
    enzyme: Stock = reads_amount(U)
    tips: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    residues: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    extend = cycle(rate=transfer * enzyme * tips * substrate,
                   per_cycle=[move(1, substrate, released), form(1, residues)], publish_extent=True)


enzyme = golgi_stock("active_st8sia2")
tips = golgi_stock("primed_ncam_chain_ends")
residues = golgi_stock("ncam_added_alpha28_neu5ac")
parts: tuple[Component, ...] = (
    NcamElongation(enzyme=enzyme, tips=tips, substrate=donor, released=cmp, residues=residues),
    synthesis(enzyme, 0 * U / T, source="Conditional NCAM processing pulse."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T mean Golgi lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, tips: 0 * U, residues: 0 * U}
