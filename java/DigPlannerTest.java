import java.util.List;

/** Plain-Java tests (no build tool needed). Run: java -ea DigPlannerTest */
public class DigPlannerTest {

    static final String HEAD =
        "id,chainage_m,joint,from_weld_m,clock,depth_pct,assessed_depth_pct,length_mm,width_mm,members,"
        + "pf_b31g_mpa,pf_mod_b31g_mpa,erf,action";

    static String row(int id, double ch, double erf, String action) {
        return id + "," + ch + ",3,1.0,3:00,50,60,80,40,1,10,10," + erf + "," + action;
    }

    public static void main(String[] args) {
        int passed = 0;
        var all = DigPlanner.read(List.of(HEAD,
            row(1, 100.0, 0.95, "SCHEDULE"),
            row(2, 102.0, 1.10, "REPAIR"),     // 2 m from #1 -> same site
            row(3, 250.0, 0.92, "SCHEDULE"),
            row(4, 400.0, 0.50, "MONITOR")));  // monitor only -> no dig

        assert all.size() == 4 : "parses every row";
        passed++;

        var sites = DigPlanner.plan(all, 3.0);
        assert sites.size() == 2 : "near anomalies share a site, MONITOR is skipped";
        passed++;
        assert sites.get(0).action().equals("REPAIR") : "REPAIR sites come first";
        passed++;
        assert sites.get(0).anomalies.size() == 2 && Math.abs(sites.get(0).worstErf() - 1.10) < 1e-9;
        passed++;

        assert DigPlanner.plan(all, 1.0).size() == 3 : "smaller gap splits the site";
        passed++;

        String md = DigPlanner.report(sites, all.size());
        assert md.contains("2 dig sites (1 REPAIR, 1 SCHEDULE)") : md;
        passed++;

        System.out.println(passed + " passed, 0 failed");
    }
}
