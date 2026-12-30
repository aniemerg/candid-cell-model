"""A finite eIF2-GTP-Met-tRNAi route for selected coding messages.

Use with_initiators(scenario, {"EZH1", "GMPS"}) on an expanded
cell scenario. Unselected translation retains direct starts. The
resolved fraction reserves the same ribosomes and uses the original
completion, protein delivery and loss. Count reserved ribosomes with
free and elongating amounts. The message is reusable. Once recruited
the ribosome can finish even if the message later becomes inactive.

Human 40S data, PMID 32589966, motivate a cap-scanning hypothesis.
Leader nt are summed from the spliced exons preceding a complete
coding region in UCSC hg38 ncbiRefSeqSelect (13 August 2025).
Different start positions, structure and upstream initiation are
unresolved. Compare a 6 nt/s estimate from mouse Krebs-2 extract
(PMID 21415006) with 100 nt/s in a reconstituted yeast system
(PMID 36334590). Neither is a human gene-specific measurement.
Combine the leader wait and an assumed extra delay into one mean.
Use one local T per 600 s. The exit split and half-availability of
loaded ternary complex are illustrative. Rejection precedes hydrolysis.

R-HSA-72669 and PMID 14698289 motivate the factor cycle. MARS1 loads
the tRNA using methionine and ATP. The ternary complex includes GTP.
Commitment releases one spent factor, one phosphate and one carrier,
counting initiator release early. Count one methionine incorporated per
commitment. Ignore scanning ATP and subunit joining costs. No second
charging or hydrolysis is assigned here. MAP1B shares the loaded pool.
This conditional route needs initiator substrates or loaded material.
For a full dependence on the traced supply, set the selected fraction
to 1. Missing material then stops recruitment to that message.
"""

from cellmodel import (
    Component, Flow, Stock, T, U, control, cycle, form, move, parameter,
    proportional, reads_amount, reads_flow, share, spend,
)
from runs.contributions.l05_exchange import spent
from runs.contributions.l05_keops import modified
from runs.contributions.l06_abcf1 import loaded
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.bl_kin_acot13 import translation as source_acot13
from runs.contributions.bl_kin_acsbg1 import translation as source_acsbg1
from runs.contributions.bl_kin_acsbg2 import translation as source_acsbg2
from runs.contributions.bl_kin_acsl3 import translation as source_acsl3
from runs.contributions.l11_ahcy import donor_ribosomes as source_ahcy
from runs.contributions.l10_ak1 import donor_ribosomes as source_ak1
from runs.contributions.bl_polycomb_epop import translation as source_epop
from runs.contributions.bl_kin_etnk2 import translation as source_etnk2
from runs.contributions.bl_polycomb_ezh1 import translation as source_ezh1
from runs.contributions.bl_kin_gk2 import translation as source_gk2
from runs.contributions.bl_kin_gk3 import translation as source_gk3
from runs.contributions.bl_kin_glyatl2 import translation as source_glyatl2
from runs.contributions.l10_gmps import expression_birth as source_gmps
from runs.contributions.l08_gnmt import donor_ribosomes as source_gnmt
from runs.contributions.l10_mat2a import donor_ribosomes as source_mat2a
from runs.contributions.l04_mat2b import donor_ribosomes as source_mat2b
from runs.contributions.bl_polycomb_mtf2 import translation as source_mtf2
from runs.contributions.bl_kin_pde3a import translation as source_pde3a
from runs.contributions.bl_kin_pde8a import translation as source_pde8a
from runs.contributions.bl_polycomb_phf19 import translation as source_phf19
from runs.contributions.bl_kin_sgpp2 import translation as source_sgpp2
from runs.contributions.bl_kin_slc27a3 import translation as source_slc27a3
from runs.contributions.bl_polycomb_suz12 import translation as source_suz12
from runs.contributions.bl_kin_them4 import translation as source_them4


class ChargedStart(Component):
    source = __doc__
    original: Flow = reads_flow(U / T)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    scanning: Stock = reads_amount(U)
    used: Stock = reads_amount(U)
    deacylated: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    fraction = parameter(0, within=(0, 1))
    half = parameter(0.125 * U, within=(0.001, 1000))
    exit_rate = parameter(1 / T, nonnegative=True)
    acceptance = parameter(1, within=(0, 1))
    direct = control(target=original, replace=original.baseline * (1 - fraction))
    access = share(scanning, capacity=exit_rate * scanning, grant=proportional)
    reject = cycle(
        rate=exit_rate * (1 - acceptance) * scanning,
        per_cycle=[move(1, scanning, free), form(1, ternary)],
        publish_extent=True,
    )
    commit = cycle(
        rate=exit_rate * acceptance * scanning,
        per_cycle=[move(1, scanning, engaged), form(1, used),
                   form(1, deacylated), form(1, phosphate)],
        publish_extent=True,
    )


def charged_start(chain):
    # The original baseline exists only in the direct control. Bind the
    # scanning cohort to Translation.initiate's very same template, loading
    # parameter and free pool, including changes to that parameter.
    request = chain.loading * chain.message * chain.free

    class Scan(ChargedStart):
        scan = cycle(
            rate=request * ChargedStart.fraction * ChargedStart.ternary
            / (ChargedStart.half + ChargedStart.ternary),
            per_cycle=[spend(1, ChargedStart.free), spend(1, ChargedStart.ternary),
                       form(1, ChargedStart.scanning)],
            publish_extent=True,
        )

    return Scan


# Symbol, translation, transcript, leader nt, nt/s, additional seconds,
# commit probability, selected fraction, half-availability in U.
CLIENTS = (
    ('ACOT13', source_acot13, 'NM_018473.4', 187, 6, 24, 0.9, 0.5, 0.0625),
    ('ACSBG1', source_acsbg1, 'NM_015162.5', 64, 6, 24, 0.9, 0.5, 0.0625),
    ('ACSBG2', source_acsbg2, 'NM_030924.5', 274, 6, 24, 0.9, 0.5, 0.0625),
    ('ACSL3', source_acsl3, 'NM_004457.5', 429, 6, 24, 0.9, 0.5, 0.0625),
    ('AHCY', source_ahcy, 'NM_000687.4', 85, 6, 24, 0.9, 0.5, 0.0625),
    ('AK1', source_ak1, 'NM_000476.3', 85, 6, 24, 0.9, 0.5, 0.0625),
    ('EPOP', source_epop, 'NM_001130677.2', 462, 6, 24, 0.9, 0.5, 0.0625),
    ('ETNK2', source_etnk2, 'NM_018208.4', 192, 6, 24, 0.9, 0.5, 0.0625),
    ('EZH1', source_ezh1, 'NM_001991.5', 132, 6, 24, 0.9, 0.5, 0.0625),
    ('GK2', source_gk2, 'NM_033214.3', 28, 6, 24, 0.9, 0.5, 0.0625),
    ('GK3', source_gk3, 'NM_001395953.1', 59, 6, 24, 0.9, 0.5, 0.0625),
    ('GLYATL2', source_glyatl2, 'NM_145016.4', 311, 6, 24, 0.9, 0.5, 0.0625),
    ('GMPS', source_gmps.translation, 'NM_003875.3', 221, 6, 24, 0.9, 0.5, 0.0625),
    ('GNMT', source_gnmt, 'NM_018960.6', 14, 6, 24, 0.9, 0.5, 0.0625),
    ('MAT2A', source_mat2a, 'NM_005911.6', 120, 6, 24, 0.9, 0.5, 0.0625),
    ('MAT2B', source_mat2b, 'NM_013283.5', 68, 6, 24, 0.9, 0.5, 0.0625),
    ('MTF2', source_mtf2, 'NM_007358.4', 244, 6, 24, 0.9, 0.5, 0.0625),
    ('PDE3A', source_pde3a, 'NM_000921.5', 748, 6, 24, 0.9, 0.5, 0.0625),
    ('PDE8A', source_pde8a, 'NM_002605.3', 307, 6, 24, 0.9, 0.5, 0.0625),
    ('PHF19', source_phf19, 'NM_015651.3', 113, 6, 24, 0.9, 0.5, 0.0625),
    ('SGPP2', source_sgpp2, 'NM_152386.4', 60, 6, 24, 0.9, 0.5, 0.0625),
    ('SLC27A3', source_slc27a3, 'NM_024330.4', 91, 6, 24, 0.9, 0.5, 0.0625),
    ('SUZ12', source_suz12, 'NM_015355.4', 240, 6, 24, 0.9, 0.5, 0.0625),
    ('THEM4', source_them4, 'NM_053055.5', 53, 6, 24, 0.9, 0.5, 0.0625),
)

parts = (Access(pool=loaded).named("met_trnai_ternary_access"),)
start = {}
routes = {}
for gene, chain, transcript, leader, velocity, lag, success, portion, midpoint in CLIENTS:
    if chain is None:
        continue
    name = gene.lower() + "_charged_start"
    pending = cell.stock(cytosol, name + "_scanning", U)
    route = charged_start(chain)(
        original=chain.initiate, free=chain.free, engaged=chain.engaged,
        ternary=loaded, scanning=pending, used=spent, deacylated=modified,
        phosphate=phosphate_c, acceptance=success, half=midpoint * U,
        exit_rate=(600 / (lag + leader / velocity)) / T,
    ).named(name)
    start[pending] = 0 * U
    parts += (route,)
    routes[gene] = (route, portion)


def with_initiators(scenario, genes, *, strict=False):
    """Move part or all of the selected initiation rates to the shared ternary route."""
    selected = {}
    for symbol in genes:
        if symbol not in routes:
            raise ValueError(f"No explicit translation with an initiator option for {symbol}")
        step, portion = routes[symbol]
        selected[step.fraction] = (1 if strict else portion) * (U / U)
    return scenario.with_parameters(selected, label="Shared Met-tRNAi supply")
