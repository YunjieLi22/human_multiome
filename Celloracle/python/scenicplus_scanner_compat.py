# CellOracle | Adapt the motif scanner interface used during prior construction.
"""Project-local fix for cached PWM thresholds retaining a different motif ID."""
from diskcache import Cache
from gimmemotifs import scanner
from gimmemotifs.motif import read_motifs


class CacheSafeScanner(scanner.Scanner):
    def set_threshold(self, *args, **kwargs):
        super().set_threshold(*args, **kwargs)
        motifs = read_motifs(self.motifs)
        missing = [m for m in motifs if m.id not in self._threshold.columns]
        if missing:
            bins = ["{:.2f}-{:.2f}".format(*b) for b in self.gc_bins]
            with Cache(scanner.CACHE_DIR) as cache:
                for motif in missing:
                    # Match GimmeMotifs' key: identical PWM and background/FPR.
                    key = "{}|{}|{:.4f}|{}".format(
                        motif.hash, self.background_hash, self.fpr, ",".join(sorted(bins)))
                    values = cache.get(key)
                    if values is None or not values.index.equals(self._threshold.index):
                        raise RuntimeError(f"Cannot safely recover threshold for {motif.id}")
                    self._threshold[motif.id] = values.to_numpy()
                    print(f"Recovered cached PWM threshold label: {values.name} -> {motif.id}", flush=True)
        self._threshold = self._threshold.loc[:, [m.id for m in motifs]]


# Apply the compatibility changes in the process that performs scanning.
def install():
    from celloracle.motif_analysis import tfinfo_core
    tfinfo_core.Scanner = CacheSafeScanner
