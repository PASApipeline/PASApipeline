"""Exercise PASA platform backports. Set PASAHOME and put its tools on PATH."""
import os
from pathlib import Path
import random
import resource
import shutil
import sqlite3
import subprocess
import tempfile
import unittest
from urllib.parse import urlencode

PASA = Path(os.environ["PASAHOME"]).resolve()
PERL = shutil.which(os.environ.get("PERL", "perl"))


def run(*args, **kwargs):
    return subprocess.run(args, check=True, text=True, **kwargs)


class PlatformTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)

    def test_minimap2(self):
        rng = random.Random(41)
        seq = "".join(rng.choices("ACGT", k=2000))
        (self.work / "ref").write_text(">chr\n" + seq + "\n")
        (self.work / "reads").write_text(">tx\n" + seq[500:1100] + "\n")
        run("samtools", "faidx", "ref", cwd=self.work)
        self.align()
        self.assert_indexed_read("chr:501-1100")

    def align(self, **kwargs):
        run(PERL, PASA / "scripts/process_minimap2_alignments.pl",
            "--genome", "ref", "--transcripts", "reads", "--output", "out.bam",
            "--CPU", "1", cwd=self.work, **kwargs)

    def assert_indexed_read(self, region):
        self.assertTrue((self.work / "out.bam.csi").is_file())
        count = run("samtools", "view", "-c", "out.bam", region,
                    cwd=self.work, capture_output=True).stdout.strip()
        self.assertEqual(count, "1")

    def test_large_coordinate(self):
        # Replay one SAM alignment at POS 600000001 without a 600 Mb reference.
        replay = self.work / "minimap2"
        replay.write_text("#!/bin/sh\ncat reads\n")
        replay.chmod(0o755)
        (self.work / "ref.mmi.ok").touch()
        (self.work / "ref.fai").write_text("chr\t600000100\t0\t80\t81\n")
        (self.work / "reads").write_text(
            "@HD\tVN:1.6\n@SQ\tSN:chr\tLN:600000100\n"
            "tx\t0\tchr\t600000001\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
        )
        self.align(env={**os.environ, "PATH": str(self.work) + ":" + os.environ["PATH"]})
        self.assert_indexed_read("chr:600000001-600000004")
        bai = subprocess.run(["samtools", "index", "-b", "out.bam"],
                             cwd=self.work, text=True, capture_output=True)
        self.assertNotEqual(bai.returncode, 0)
        self.assertIn("cannot be stored", bai.stderr)

    def test_finite_stack(self):
        def cap_stack():
            resource.setrlimit(resource.RLIMIT_STACK, (8 * 1024**2, 8 * 1024**2))
        result = run(PERL, "-I" + str(PASA / "PerlLib"), "-MSingleLinkageClusterer", "-e",
                     'my @c = SingleLinkageClusterer::build_clusters([qw(a b)], [qw(b c)], [qw(d e)]);'
                     ' print join(",", sort map {join("", sort @$_)} @c);',
                     capture_output=True, preexec_fn=cap_stack)
        self.assertEqual(result.stdout, "abc,de")

    def test_pasa_lookup(self):
        (self.work / "pasa").symlink_to(shutil.which("pasa"))
        for lib in (PASA / "PerlLib", PASA / "PasaWeb/cgi-bin/PerlLib"):
            if not lib.is_dir():
                continue
            with self.subTest(lib=lib):
                run(PERL, "-I" + str(lib), "-MCDNA::PASA_alignment_assembler", "-e",
                    'my $bin = "$ENV{PATH}/pasa";'
                    ' for (1..2) { my $a = CDNA::PASA_alignment_assembler->new;'
                    ' die unless $a->{pasa_bin} eq $bin; $ENV{PATH} = "/nonexistent"; }',
                    env={**os.environ, "PATH": str(self.work)})

    def test_fasta_lookup(self):
        fasta = shutil.which("fasta")
        (self.work / "fasta").symlink_to(fasta)
        run(PERL, "-I" + str(PASA / "PerlLib"), "-e",
            'require "fasta.ph"; my $seq = "ARNDWYSPQFCVLMKGHITE" x 5;'
            ' for (1..3) { my ($id,$n) = perform_fasta_align($seq,$seq);'
            ' die unless $id == 100 && $n == 100; $ENV{PATH} = "/nonexistent";'
            ' if ($_ == 2) { $FASTAPATH = $ARGV[0]; unlink $ARGV[1] or die $!; } }',
            fasta, str(self.work / "fasta"), env={**os.environ, "PATH": str(self.work)})

    @unittest.skipUnless(os.environ.get("TEST_PASAWEB") == "1", "set TEST_PASAWEB=1 with web Perl dependencies")
    def test_graph_cgi(self):
        db = self.work / "splice.sqlite"
        with sqlite3.connect(db) as conn:
            schema = (PASA / "schema/cdna_alignment_sqliteschema").read_text()
            conn.executescript("BEGIN;\n" + schema)
            for kind in ("alt_acceptor", "alt_donor"):
                for pos in (10, 20, 30):
                    conn.execute("INSERT INTO splice_variation(cdna_acc,lend,rend,orient,type) VALUES(?,?,?,?,?)",
                                 ("tx", pos, 100, "+", kind))
            conn.executemany("INSERT INTO alt_splice_link VALUES(?,?)", [(1,2), (1,3), (4,5), (4,6)])
        cgi = PASA / "PasaWeb/cgi-bin"
        env = {**os.environ, "REQUEST_METHOD": "GET", "QUERY_STRING": urlencode({"db": str(db)}),
               "WEBSERVER_TMP": str(self.work), "DBI_DRIVER": "SQLite"}
        index = run(PERL, "-I" + str(cgi), cgi / "index.cgi", cwd=cgi, env=env, capture_output=True).stdout
        self.assertIn(f"<h1>PASA Database {db} Report</h1>", index)
        page = run(PERL, "-I" + str(cgi), cgi / "alt_donor_acceptor_deltas.cgi",
                   env=env, capture_output=True).stdout
        self.assertIn("Content-Type: text/html", page)
        for kind in ("alt_donor", "alt_acceptor"):
            png, = self.work.glob(kind + ".*.png")
            self.assertIn(str(png), page)
            self.assertEqual(png.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")

    def test_web_build_dependencies(self):
        recipe = PASA / "Docker/Dockerfile"
        if not recipe.exists():
            self.skipTest("packaged PASA omits Docker recipe")
        packages = recipe.read_text().split()
        for package in ("libcgi-pm-perl", "libgd-graph-perl"):
            self.assertIn(package, packages)


if __name__ == "__main__":
    unittest.main()
