"""At equal recovered AP2 compare epsin cargo capture and GAPVD1
uncoating with varying AAK1 and a finite bud-ready membrane cohort.

Each marked pit holds AP2, clathrin, EPN3, PIP2 and one phosphate.
Each released patch retains the AP2 phosphate until GAPVD1 turnover.
Include the bud-ready pulse in membrane totals alongside coated,
GAPVD1-bound and early endosome patches. Exclude EGFR-bound pits.
Compare AP1B use of clathrin when HSPA8 is limiting at fixed GTP.
After scission the AP2 patch counts the membrane unit and detached
counts its EPN3, PIP2 and clathrin. Their subsequent release kinetics
are independent. Do not add detached as a second membrane unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_epsin_egfr import competent
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dnm1 import active as dynamin, detached
# Retain this handle for cargo-specific branches with rapid coat return.
from runs.contributions.l11_epn3 import membrane
from runs.contributions.l11_gapvd1 import coated
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuTwoPhosphorylation(Component):
    source = (
        "Reactome R-HSA-8856813. PMID 11877461 AAK1 bound to alpha "
        "adaptin phosphorylates mu2. PMID 14617351 clathrin stimulation. "
        "Use one AP2M1 Thr156 per AP2 heterotetramer with either alpha "
        "isoform, one beta2 and one sigma2. Assume catalytic encounters "
        "on EPN3 pits, other cargo permissive and H+ buffered. Assume marking at "
        "1/T at unit kinase and ATP. Hepatocyte total subunit counts "
        "and lifetimes (PMIDs 35579278 and 29449567) lack assembled "
        "fraction, ploidy and unit mappings. Reuse existing coat turnover."
    )
    kinase: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * pit * atp,
                 per_cycle=[move(1, pit, marked), move(1, atp, adp)], publish_extent=True)


class AmphiphysinRecruitment(Component):
    source = (
        "Reactome R-HSA-8868236, PMID 16413297. Choose neuronal AMPH "
        "dimer and DNM1 team. PMID 25232009 finds multi-subunit DNM2 "
        "collars, so use one pooled team and one representative GTP "
        "as in l11_dnm1, without assigning a DNM1 subunit count. "
        "Assume stable AMPH cohort and protect bound dynamin. Borrow "
        "EPN3 unit recruitment, 2 T residence and DNM1 scission scale. "
        "Count BAR and neck states as marked pits, each holding one "
        "AMPH dimer, only neck holding dynamin. Water buffered. "
        "R-HSA-8868661 and PMID 16798879 support scission before "
        "the major auxilin burst. Deliver one EPN3 coat to the shared "
        "DNAJC6 and HSPA8 route per GTP-driven release. AP2 clearance "
        "can proceed separately through GAPVD1."
    )
    marked: Stock = reads_amount(U)
    amph: Stock = reads_amount(U)
    bar: Stock = reads_amount(U)
    team: Stock = reads_amount(U)
    neck: Stock = reads_amount(U)
    bud: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    release = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    team_access = share(team, capacity=ceiling * team, grant=proportional)
    bar_access = share(bar, capacity=ceiling * bar, grant=proportional)
    neck_access = share(neck, capacity=ceiling * neck, grant=proportional)
    recruit = cycle(rate=binding * marked * amph,
                    per_cycle=[move(1, marked, bar), spend(1, amph)])
    unbind = cycle(rate=escape * bar, per_cycle=[move(1, bar, marked), form(1, amph)])
    assemble = cycle(rate=binding * bar * team,
                     per_cycle=[move(1, bar, neck), spend(1, team)], publish_extent=True)
    disassemble = cycle(rate=escape * neck, per_cycle=[move(1, neck, bar), form(1, team)])
    dispatch = cycle(rate=release * neck * bud * gtp,
                     per_cycle=[move(1, neck, patch), spend(1, bud), form(1, coat),
                                form(1, amph), form(1, team), move(1, gtp, gdp), form(1, pi)],
                     publish_extent=True)


kinase = cell.stock(cytosol, "active_pit_aak1", U)
marked = cell.stock(cytosol, "epn3_clathrin_pt156_ap2", U)
bud = cell.stock(cytosol, "ap2_bud_ready_membrane", U)
amph = cell.stock(cytosol, "available_amph_dimer", U)
bar = cell.stock(cytosol, "amph_pt156_pit", U)
neck = cell.stock(cytosol, "dnm1_amph_pt156_pit", U)
parts: tuple[Component, ...] = (
    MuTwoPhosphorylation(kinase=kinase, pit=competent, marked=marked, atp=atp_c, adp=adp_c),
    AmphiphysinRecruitment(marked=marked, amph=amph, bar=bar, team=dynamin, neck=neck,
                           bud=bud, patch=coated, coat=detached,
                           gtp=gtp, gdp=gdp, pi=phosphate_c),
    synthesis(kinase, 0 * U / T, source="Optional active pit input."),
    degradation(kinase, 0.05 / T, source="Borrow GAK 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (kinase, marked, bud, amph, bar, neck)}
