import csv
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))

from ecg_qrs.tables import audit_disagreement, export


class PublicationTests(unittest.TestCase):
    def test_rebuild_matches_manuscript(self):
        with tempfile.TemporaryDirectory() as td:
            report=export(ROOT/"results",Path(td))
            self.assertEqual(len(report["tables_recomputed_from_aggregates"]),6)
            self.assertEqual(len(list(Path(td).glob("*.csv"))),37)
            table=list(csv.reader(io.StringIO((Path(td)/"Table_9_B.csv").read_text(encoding="utf-8"))))
            row=next(r for r in table if r[:2]==["LVH / 0.5","DeepFilter"])
            self.assertEqual(row[2:5],["14.6 [12.8, 16.5]","11.4 [9.7, 13.2]","10.5 [8.9, 12.2]"])

    def test_paired_disagreement_and_sign(self):
        self.assertEqual(audit_disagreement(ROOT/"results"),{"original":37,"scalar":35})

    def test_checkpoint_manifest_exposes_hashes(self):
        models=json.loads((ROOT/"configs"/"checkpoints.json").read_text(encoding="utf-8"))
        self.assertEqual(len(models),19)
        self.assertEqual(len({(m["model"],m["seed"]) for m in models}),19)
        self.assertTrue(all(len(m["sha256"])==64 for m in models))


if __name__=="__main__":
    unittest.main()
