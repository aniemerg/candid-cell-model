"""Two sequential sialylations compete with glycopeptide exit.

Add the four sialylated states to the l11_b4galt1 peptide balance.
Count mono once and di twice for incorporated Neu5Ac, including exported
material. Each step returns one CMP for SLC35A1 antiport and draws from
the same luminal donor allocation as core-1 sialylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l03_dystroglycan import golgi_stock, cmp
from runs.contributions.l06_st6galnac2 import donor
from runs.contributions.l11_b4galt1 import processed, GlycopeptideExit
from runs.contributions.l12_lactose import GalTransfer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LacNAcSialylation(GalTransfer):
    source = (
        "PMC4304113 human ST3GAL4 acts on type II LacNAc. O43173 "
        "RHEA:77367, PMID 10766765 ST8SIA3 accepts sialylated LacNAc "
        "on glycoproteins. Resolve alpha2,3 priming then one alpha2,8 "
        "addition. Reuse GalTransfer stoichiometry with CMP-Neu5Ac/CMP "
        "and buffered protons. PMID 26192331 apparent Km 2.6 mM with "
        "6-sulfated acceptor at 1 mM donor is not assigned to this "
        "unsulfated glycopeptide. Assume both steps take 1 T at unit "
        "enzyme and donor to compare processing against 2 T exit."
    )


class TerminalAccess(Component):
    source = "Match glycopeptide access before and after galactosylation."
    sites: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(sites, capacity=limit * sites, grant=proportional)


prime = golgi_stock("active_st3gal4")
extend = golgi_stock("active_st8sia3")
mono = golgi_stock("glycopeptide_23_sialyl_lacnac")
di = golgi_stock("glycopeptide_28_23_disialyl_lacnac")
mono_out = cell.stock(cytosol, "secreted_glycopeptide_23_sialyl_lacnac", U)
di_out = cell.stock(cytosol, "secreted_glycopeptide_28_23_disialyl_lacnac", U)
parts: tuple[Component, ...] = (
    TerminalAccess(sites=processed),
    LacNAcSialylation(active=prime, donor=donor, acceptor=processed,
                      product=mono, released=cmp).named("st3gal4_prime"),
    LacNAcSialylation(active=extend, donor=donor, acceptor=mono,
                      product=di, released=cmp).named("st8sia3_extend"),
    GlycopeptideExit(substrate=mono, processed=di, early=mono_out, mature=di_out).named("sialylated_exit"),
    # The primed terminus is spent by the alpha2,8 extension above, by the
    # exit, and now by the alpha1,3 fucosylation to sialyl Lewis X of
    # l10b_slex, R-HSA-9605682. Three components draw on it, so it needs one
    # sharing policy, declared here with the stock. Same two equivalents per
    # T as the acceptor before sialylation. No import of that module is
    # added here.
    TerminalAccess(sites=mono).named("st8sia3_primed_access"),
    *(part for enzyme in (prime, extend) for part in (
        synthesis(enzyme, 0 * U / T, source="Supply a selected Golgi enzyme pulse only."),
        degradation(enzyme, 0.05 / T, source="Borrow ST6GALNAC2 20 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (prime, extend, mono, di, mono_out, di_out)}
