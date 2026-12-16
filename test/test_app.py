import base64
import gzip
import os
import sys
import tempfile
import unittest

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.dirname(__file__))

import app  # noqa: E402
import make_test_data  # noqa: E402
from methylmap import import_data  # noqa: E402
from methylmap import plots  # noqa: E402
from methylmap.process_1000Genomes import process_1000Genomes  # noqa: E402
from methylmap.region import Region, RegionError  # noqa: E402

WINDOW = "chr20:58839718-58911192"


def as_upload(data, filename):
    """A Dash upload's contents for these bytes"""
    if filename.endswith(".gz"):
        data = gzip.compress(data)
    return "data:application/octet-stream;base64," + base64.b64encode(data).decode()


class TestData(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        make_test_data.main(cls.tmp.name)
        cls.args = app.get_args(
            [
                "--db",
                os.path.join(cls.tmp.name, "1000Genomes_all.tsv.gz"),
                "--gff",
                os.path.join(cls.tmp.name, "annotation", "gencode_sorted.gff3.gz"),
                "--annotationdir",
                os.path.join(cls.tmp.name, "annotation"),
            ]
        )

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()


class AppTests(TestData):
    def test_routes_answer(self):
        client = app.create_app(self.args).server.test_client()
        for path in ("/", "/_dash-layout", "/_dash-dependencies"):
            with self.subTest(path=path):
                self.assertEqual(client.get(path).status_code, 200)
        self.assertIn(b"<title>methylmap</title>", client.get("/").data)

    def test_base_path(self):
        client = app.create_app(self.args, base_path="sub").server.test_client()
        response = client.get("/sub/_dash-layout")
        self.assertEqual(response.status_code, 200)
        self.assertTrue(response.content_type.startswith("application/json"))

    def test_oversized_requests_are_rejected(self):
        server = app.create_app(self.args).server
        self.assertEqual(server.config["MAX_CONTENT_LENGTH"], app.MAX_REQUEST_BYTES)

    def test_1000genomes_plots(self):
        data = process_1000Genomes(self.args.db, Region(WINDOW))
        data = data.reset_index(level="chrom", drop=True)
        self.assertEqual(data.shape[1], len(make_test_data.SAMPLES))
        for dendro in (False, True):
            for annotation, simplify in ((False, False), (True, True), (True, False)):
                with self.subTest(dendro=dendro, annotation=annotation, simplify=simplify):
                    num_row = 2 if dendro else 1
                    num_col = 2 if annotation else 1
                    fig = app.process_fig(
                        data.copy(),
                        dendro,
                        plots.create_subplots(num_col, num_row),
                        num_row,
                        num_col,
                        WINDOW,
                        annotation,
                        simplify,
                        self.args.gff,
                        "Viridis",
                    )
                    self.assertGreater(len(fig.data), 0)

    def test_unknown_chromosome_gives_empty_table(self):
        data = process_1000Genomes(self.args.db, Region("chr2:1-1000"))
        self.assertTrue(data.empty)

    def test_validate_input_1000genomes(self):
        validate = app.validate_input_1000Genomes
        self.assertIs(validate(WINDOW, self.args), True)
        self.assertIs(validate("chr20:58,839,718-58,911,192", self.args), True)
        self.assertIn("Invalid chromosome", validate("chrZ:1-100", self.args))
        self.assertIn("No data", validate("chr20:1-100", self.args))
        self.assertIn("too large", validate("chr20:1-2000000", self.args))
        for text in ("GNAS", "chr1:1-2-3", "chr1:a-b", "chr1 :1-2", None, "x;ls:1-2"):
            with self.subTest(text=text):
                self.assertIs(validate(text, self.args), False)

    def test_gene_names_are_looked_up(self):
        genes = app.make_gene_to_coords_dict(self.args.gff)
        box = {"props": {"value": "gnas"}}
        self.assertEqual(
            app.window_input_1000Genomes(self.args, box, genes, None),
            "chr20:58839718-58911192",
        )
        box = {"props": {"value": "nosuchgene"}}
        self.assertEqual(
            app.window_input_1000Genomes(self.args, box, genes, None), app.FORMAT_ERROR
        )


class AnnotationTests(TestData):
    def test_only_annotation_files_found_at_startup(self):
        allowed = set(app.annotation_options(self.args.annotationdir))
        self.assertEqual(allowed, {"gencode"})
        self.assertTrue(
            app.annotation_path(self.args.annotationdir, "gencode", allowed).endswith(
                "gencode_sorted.gff3.gz"
            )
        )
        for name in ("../gencode", "../../etc/passwd", "/etc/passwd", None, 1):
            with self.subTest(name=name):
                self.assertIsNone(
                    app.annotation_path(self.args.annotationdir, name, allowed)
                )


class InputTests(unittest.TestCase):
    def test_parse_region_text(self):
        self.assertEqual(app.parse_region_text("chr1:1,000-2,000"), ("chr1", 1000, 2000))
        for text in ("chr1:1-2-3", "chr1:-5-10", "chr1", "", None, "chr1:1-2 --help"):
            with self.subTest(text=text):
                self.assertIsNone(app.parse_region_text(text))

    def test_validate_input(self):
        self.assertIs(app.validate_input("chr1:1-100"), True)
        self.assertIn("less than", app.validate_input("chr1:100-1"))
        self.assertIs(app.validate_input("chr1:1-2-3"), False)

    def test_stored_frame_is_untrusted(self):
        frame = pd.DataFrame({"a": [0.1, 0.2]}, index=[1.0, 2.0])
        restored = app.stored_frame(frame.to_json(orient="split"))
        self.assertEqual(restored["a"].tolist(), [0.1, 0.2])
        for data in (None, "error", "{}", "[1, 2]", 5, '{"data": 1}'):
            with self.subTest(data=data):
                self.assertIsNone(app.stored_frame(data))


class RegionTests(unittest.TestCase):
    def test_bad_regions_raise_instead_of_exiting(self):
        for text in ("chr1", "chr1:a-b", "chr1:10-5", None):
            with self.subTest(text=text):
                with self.assertRaises(RegionError):
                    Region(text)

    def test_zooming_out_stays_on_the_chromosome(self):
        region = Region("chr1:100-1100") * 10
        self.assertEqual(region.begin, 0)
        self.assertEqual((Region("chr1:1000-2000") / 10).size, 100)


class UploadTests(unittest.TestCase):
    table = (
        "chrom\tposition\tA\tB\n"
        + "".join(f"chr1\t{p}.0\t0.1\t0.9\n" for p in range(1000, 2000, 10))
    ).encode()

    def test_tsv_and_gz_uploads(self):
        for filename in ("table.tsv", "table.tsv.gz"):
            with self.subTest(filename=filename):
                contents = as_upload(self.table, filename)
                self.assertEqual(import_data.decode_upload(contents, filename), self.table)
                df = import_data.parse_modfrequencytable(
                    False, Region("chr1:1100-1200"), contents, filename
                )
                self.assertEqual(df.shape, (11, 2))
                df = import_data.parse_modfrequencytable(False, None, contents, filename)
                self.assertEqual(len(df), 100)

    def test_bad_uploads_are_rejected(self):
        for contents, filename in (
            ("no comma", "x.tsv"),
            ("data:;base64,!!!", "x.tsv"),
            ("data:;base64," + base64.b64encode(b"not gzip").decode(), "x.tsv.gz"),
            (None, "x.tsv"),
        ):
            with self.subTest(contents=contents):
                with self.assertRaises(import_data.UploadError):
                    import_data.decode_upload(contents, filename)

    def test_size_limits(self):
        original = import_data.MAX_UPLOAD_BYTES, import_data.MAX_DECOMPRESSED_BYTES
        try:
            import_data.MAX_UPLOAD_BYTES = 1000
            with self.assertRaises(import_data.UploadError):
                import_data.decode_upload(as_upload(b"x" * 2000, "x.tsv"), "x.tsv")
            # a small .gz that expands a lot
            import_data.MAX_DECOMPRESSED_BYTES = 10_000
            bomb = as_upload(b"\0" * 100_000, "x.tsv.gz")
            self.assertLess(len(bomb), 1000)
            with self.assertRaises(import_data.UploadError):
                import_data.decode_upload(bomb, "x.tsv.gz")
        finally:
            import_data.MAX_UPLOAD_BYTES, import_data.MAX_DECOMPRESSED_BYTES = original

    def test_unreadable_upload_gives_none(self):
        self.assertIsNone(
            import_data.parse_modfrequencytable(False, None, "garbage", "x.tsv")
        )


if __name__ == "__main__":
    unittest.main()
