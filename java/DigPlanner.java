import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;

/**
 * Turns the analyser's anomalies.csv into a dig list: anomalies that need action
 * and sit close together along the line are grouped into one excavation site,
 * and sites are ranked by their worst ERF.
 *
 * Usage: java DigPlanner results/anomalies.csv results/dig_list.md [siteGapMetres]
 */
public class DigPlanner {

    record Anomaly(int id, double chainage, int joint, double fromWeld, String clock,
                   int depthPct, int lengthMm, double erf, String action) {}

    static class Site {
        final List<Anomaly> anomalies = new ArrayList<>();
        double start, end;

        double worstErf() { return anomalies.stream().mapToDouble(Anomaly::erf).max().orElse(0); }

        String action() {
            return anomalies.stream().anyMatch(a -> a.action().equals("REPAIR")) ? "REPAIR" : "SCHEDULE";
        }
    }

    static List<Anomaly> read(List<String> lines) {
        List<Anomaly> out = new ArrayList<>();
        String[] head = lines.get(0).split(",");
        List<String> h = List.of(head);
        for (String line : lines.subList(1, lines.size())) {
            if (line.isBlank()) continue;
            String[] c = line.split(",");
            out.add(new Anomaly(
                Integer.parseInt(c[h.indexOf("id")]),
                Double.parseDouble(c[h.indexOf("chainage_m")]),
                Integer.parseInt(c[h.indexOf("joint")]),
                Double.parseDouble(c[h.indexOf("from_weld_m")]),
                c[h.indexOf("clock")],
                Integer.parseInt(c[h.indexOf("depth_pct")]),
                Integer.parseInt(c[h.indexOf("length_mm")]),
                Double.parseDouble(c[h.indexOf("erf")]),
                c[h.indexOf("action")]));
        }
        return out;
    }

    /** Groups actionable anomalies whose gap along the line is at most siteGap metres. */
    static List<Site> plan(List<Anomaly> all, double siteGap) {
        List<Anomaly> todo = new ArrayList<>(all.stream()
            .filter(a -> !a.action().equals("MONITOR")).toList());
        todo.sort(Comparator.comparingDouble(Anomaly::chainage));
        List<Site> sites = new ArrayList<>();
        Site cur = null;
        for (Anomaly a : todo) {
            if (cur == null || a.chainage() - cur.end > siteGap) {
                cur = new Site();
                cur.start = a.chainage();
                sites.add(cur);
            }
            cur.anomalies.add(a);
            cur.end = a.chainage();
        }
        sites.sort(Comparator.comparing((Site s) -> s.action().equals("REPAIR") ? 0 : 1)
            .thenComparing(Comparator.comparingDouble(Site::worstErf).reversed()));
        return sites;
    }

    static String report(List<Site> sites, int total) {
        StringBuilder sb = new StringBuilder("# Dig list\n\n");
        long repairs = sites.stream().filter(s -> s.action().equals("REPAIR")).count();
        sb.append(String.format("%d anomalies reported, %d dig sites (%d REPAIR, %d SCHEDULE).%n%n",
            total, sites.size(), repairs, sites.size() - repairs));
        sb.append("| Rank | Action | Chainage (m) | Joint | Anomalies | Worst ERF | Deepest |\n");
        sb.append("|---|---|---|---|---|---|---|\n");
        int rank = 1;
        for (Site s : sites) {
            Anomaly worst = s.anomalies.stream().max(Comparator.comparingDouble(Anomaly::erf)).get();
            int deepest = s.anomalies.stream().mapToInt(Anomaly::depthPct).max().getAsInt();
            sb.append(String.format("| %d | %s | %.1f–%.1f | %d | %d | %.3f (id %d, %s o'clock) | %d%% |%n",
                rank++, s.action(), s.start, s.end, worst.joint(), s.anomalies.size(),
                worst.erf(), worst.id(), worst.clock(), deepest));
        }
        return sb.toString();
    }

    public static void main(String[] args) throws IOException {
        if (args.length < 2) {
            System.err.println("usage: java DigPlanner anomalies.csv dig_list.md [siteGapMetres]");
            System.exit(2);
        }
        double gap = args.length > 2 ? Double.parseDouble(args[2]) : 3.0;
        List<Anomaly> all = read(Files.readAllLines(Path.of(args[0])));
        List<Site> sites = plan(all, gap);
        Files.writeString(Path.of(args[1]), report(sites, all.size()));
        System.out.printf("%d anomalies -> %d dig sites, written to %s%n", all.size(), sites.size(), args[1]);
    }
}
