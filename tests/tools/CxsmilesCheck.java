// Parses CXSMILES strings with CDK (the reference CXSMILES parser; LipidOracle validates against it) and prints what it read.
// Used by tests/test_lipid_cxsmiles.py:
//   java -cp mzdesk/lib/MetFragCommandLine-2.5.2.jar tests/tools/CxsmilesCheck.java  < strings.txt
// One input line per string. One output line per input line, tab-separated:
//   OK <SRU Sgroups> <multicenter (m:) groups> <atom labels> <title>     or     ERROR <message>
// Atom labels: CDK turns a labelled atom ($...$) into a pseudo atom with that label; the "*" atoms are not counted.
// The title is the text after the |...| block (LipidOracle's constrain(...) and swappable(...) tokens).
// Strict mode: the SMILES part must follow the grammar exactly (no lenient fix-ups, e.g. C%1CC%1 is an error). It does not cover the
// |...| layer: CDK does not fail on an unreadable layer but keeps it as the title, so the test checks that no title contains "|".
// Needs a JDK 11 or newer (single-file source launch); the test skips when the java on PATH cannot do that.

import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;

import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IPseudoAtom;
import org.openscience.cdk.sgroup.Sgroup;
import org.openscience.cdk.sgroup.SgroupType;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;

public class CxsmilesCheck {
    public static void main(String[] args) throws Exception {
        SmilesParser parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        parser.setStrict(true);
        BufferedReader in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
        StringBuilder out = new StringBuilder();
        String line;
        while ((line = in.readLine()) != null) {
            try {
                IAtomContainer mol = parser.parseSmiles(line);
                int sru = 0, multicenter = 0, labels = 0;
                Iterable<Sgroup> sgroups = mol.getProperty("cdk:CtabSgroups");
                if (sgroups != null) {
                    for (Sgroup sg : sgroups) {
                        if (sg.getType() == SgroupType.CtabStructureRepeatUnit) sru++;
                        else if (sg.getType() == SgroupType.ExtMulticenter) multicenter++;
                    }
                }
                for (IAtom atom : mol.atoms()) {
                    if (atom instanceof IPseudoAtom) {
                        String label = ((IPseudoAtom) atom).getLabel();
                        if (label != null && !label.isEmpty() && !"*".equals(label)) labels++;
                    }
                }
                String title = mol.getTitle();
                out.append("OK\t").append(sru).append('\t').append(multicenter).append('\t').append(labels).append('\t')
                   .append(title == null ? "" : title.replace('\t', ' ')).append('\n');
            } catch (Exception e) {
                String msg = String.valueOf(e.getMessage()).replace('\n', ' ').replace('\t', ' ');
                out.append("ERROR\t").append(msg).append('\n');
            }
        }
        System.out.print(out);
    }
}
