"""A MegaBACE text export's Run Info header must not become scans."""
import analyzer_core as A

HEADER = """Run Info for the file : E:\\MegaBACE\\Raw data\\241001Run01\\A11.rsd
Sample name : A11
Plate name : 241001
Gradient  52-48 C, 0,3C step i 2,5 minutter
Run Voltage : 7.75
Injection time : 15
Run start time : Wed Oct 24 10:17:53 2001
Number of lines : 3
Scan\t  Channel1\t  Channel2\t  Channel3\tChannel4\t Current

"""


def test_header_numbers_are_not_scans(tmp_path):
    p = tmp_path / "A11.TXT"
    p.write_text(HEADER + "0\t\t135\t\t165\t\t592\t\t45\t\t54\n"
                          "1\t\t155\t\t152\t\t586\t\t63\t\t54\n"
                          "2\t\t149\t\t150\t\t586\t\t60\t\t55\n")
    d = A.load_text_trace(p)
    assert d.raw.shape == (3, 4)
    assert list(d.raw[0]) == [135, 165, 592, 45]
    assert list(d.current) == [54, 54, 55]
