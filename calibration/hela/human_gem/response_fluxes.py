"""Compare actual, cell-hour-weighted reaction rates across live challenges.

The interventions all begin with the same population. Divide the signed
and gross extents by actual cell-hours separately for each of the next two
phases. No choice of alternate pathway is inferred from the fed solution.
"""

import numpy as np

from runs.hela_gem.files import write_csv, write_json
from runs.hela_gem.genome_report import THRESHOLD, interval_fluxes
from runs.hela_gem.host_flux import KineticRecords


class ResponseFluxes:
    def __init__(self):
        self.rows = []
        self.totals = {}
        self.reference = {}
        self.union = set()

    def capture(self, adapter, case, phase, segment):
        k = KineticRecords(adapter)
        s = adapter.solver.genome.s
        net, gross, additional = np.zeros((3, len(s.ids)))
        hours = 0.0
        for _, _, dt, signed, total, extra in interval_fluxes(adapter, k, segment):
            hours += dt
            net += signed
            gross += total
            additional += extra
        dx = segment.end.state - segment.windows[0].state
        pools = k.exchanges_by_pool(case, dx, dx[adapter.y.paths], net)
        residual = max(abs(r["residual_pmol"]) for r in pools)
        active = np.flatnonzero(gross > THRESHOLD)
        if case == "fed":
            self.reference[phase] = set(active)
        ref = self.reference[phase]
        self.union.update(s.ids[j] for j in active)
        self.totals.setdefault(case, {})[phase] = dict(
            start_h=segment.windows[0].time_h,
            end_h=segment.end.time_h,
            live_cell_hours=hours,
            active=len(active),
            active_beyond_panel=int((~k.tracked[active]).sum()),
            active_only_here_vs_fed=len(set(active) - ref),
            active_only_fed=len(ref - set(active)),
            max_abs_exchange_error_pmol=residual,
        )
        for j in active:
            self.rows.append(
                dict(
                    case=case,
                    phase=phase,
                    reaction_id=s.ids[j],
                    net_fmol_cell_h=net[j] * 1000 / hours,
                    gross_fmol_cell_h=gross[j] * 1000 / hours,
                    full_allocation_gross_fmol_cell_h=additional[j] * 1000 / hours,
                    gross_pmol=gross[j],
                )
            )

    def save(self, out):
        write_csv(out / "intervention_reactions.csv", self.rows)
        write_json(
            out / "intervention_coverage.json",
            dict(
                threshold_gross_pmol=THRESHOLD,
                union_active=len(self.union),
                scope="Only hours 8–16 of exposure and 16–24 after restoration. One fed control with matching renewals. Entries above threshold per phase. Omitted rows fall below threshold or have unresolved turnover. Net rates follow source directions. Full allocation is included in gross.",
                conditions=self.totals,
            ),
        )
