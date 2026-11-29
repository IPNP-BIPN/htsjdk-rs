/*
 * What htsjdk's SAMLineParser does with an empty field, at each stringency.
 *
 * 5.0.0 reports "Empty field at position N" through the stringency, so only STRICT refuses on
 * that alone; at LENIENT and SILENT the line goes on through the rest of the parser, where an
 * empty number is still fatal and an empty name or CIGAR is not.
 *
 * Output: <case>.in <TAB> <the line, tabs written as \t>
 *     and: <case>.<STRINGENCY> <TAB> ok <TAB> <getSAMString, newline stripped>
 *     or: <case>.<STRINGENCY> <TAB> err <TAB> <exception class>
 */

import htsjdk.samtools.*;

public class SamEmptyFieldDump {

    static final String[] BASE = {
        "r1", "99", "chr1", "100", "60", "4M", "=", "300", "250", "ACGT", "?@AB", "NM:i:0", "XA:Z:x"
    };

    static String line(final int empty) {
        final String[] f = BASE.clone();
        if (empty >= 0) f[empty] = "";
        return String.join("\t", f);
    }

    public static void main(final String[] args) {
        final SAMFileHeader header = new SAMFileHeader();
        header.getSequenceDictionary().addSequence(new SAMSequenceRecord("chr1", 1000));
        final String[] names = {
            "qname", "flag", "rname", "pos", "mapq", "cigar", "rnext", "pnext", "tlen", "seq", "qual", "tag"
        };
        final java.util.List<String[]> cases = new java.util.ArrayList<>();
        cases.add(new String[] {"none", line(-1)});
        for (int i = 0; i < names.length; i++) cases.add(new String[] {names[i], line(i)});
        cases.add(new String[] {"trailing_tab", line(-1) + "\t"});
        cases.add(new String[] {"trailing_tabs", line(-1) + "\t\t"});
        cases.add(new String[] {"unmapped_qname", "\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t?@AB"});
        for (final String[] c : cases) {
            System.out.println(c[0] + ".in\t" + c[1].replace("\t", "\\t"));
            for (final ValidationStringency s : new ValidationStringency[] {
                ValidationStringency.STRICT, ValidationStringency.LENIENT, ValidationStringency.SILENT
            }) {
                final SAMLineParser p = new SAMLineParser(new DefaultSAMRecordFactory(), s, header, null, null);
                String out;
                try {
                    out = "ok\t" + p.parseLine(c[1]).getSAMString().replace("\n", "");
                } catch (final Exception e) {
                    out = "err\t" + e.getClass().getSimpleName();
                }
                System.out.println(c[0] + "." + s + "\t" + out);
            }
        }
    }
}
