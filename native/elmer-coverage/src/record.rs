//! One row of the coverage results, and its `results.tsv` form.

use crate::child::Verdict;

#[derive(Clone, Debug, PartialEq)]
pub struct Record {
    pub name: String,
    pub nprocs: u32,
    pub verdict: Verdict,
    /// Seconds spent on the native run (staging excluded).
    pub secs: f64,
    /// Solver library stems the case uses, lowercase.
    pub libs: Vec<String>,
    /// Every known blocker, `class: name`, in report order.
    pub blockers: Vec<String>,
    /// Failed comparison, fatal message or refusal text.
    pub detail: String,
    /// The reference comparisons of the runs before the last one
    /// (`EXECUTE_ELMER_SOLVER(x.sif)` steps), `x.sif: Solver 1 PASSED: Norm
    /// = .. RefNorm = ..`. ctest judges only the last run's `TEST.PASSED`,
    /// so these do not decide the verdict; they are kept to be seen.
    pub steps: Vec<String>,
}

impl Record {
    /// The first missing feature of a test the native path does not run.
    pub fn first(&self) -> Option<&str> {
        self.blockers.first().map(String::as_str)
    }
}

pub const HEADER: &str = "test\tnprocs\tverdict\tsecs\tlibs\tblockers\tdetail\tsteps";

/// The header before the `steps` column, still read.
const HEADER_V1: &str = "test\tnprocs\tverdict\tsecs\tlibs\tblockers\tdetail";

fn clean(s: &str) -> String {
    s.replace(['\t', '\n', '\r'], " ")
}

/// [`to_tsv`] preceded by a `# commit <sha> date <date>` line naming the
/// build the rows came from, which [`stamp_of`] reads back.
pub fn to_tsv_stamped(records: &[Record], commit: &str, date: &str) -> String {
    format!("# commit {} date {}\n{}", clean(commit), clean(date), to_tsv(records))
}

/// The commit and date of a [`to_tsv_stamped`] file.
pub fn stamp_of(text: &str) -> Option<(String, String)> {
    let rest = text.lines().next()?.strip_prefix("# commit ")?;
    let (commit, date) = rest.split_once(" date ")?;
    Some((commit.to_string(), date.to_string()))
}

pub fn to_tsv(records: &[Record]) -> String {
    let mut out = format!("{HEADER}\n");
    for r in records {
        out.push_str(&format!(
            "{}\t{}\t{}\t{:.2}\t{}\t{}\t{}\t{}\n",
            clean(&r.name),
            r.nprocs,
            r.verdict.name(),
            r.secs,
            r.libs.join(","),
            clean(&r.blockers.join(" || ")),
            clean(&r.detail),
            clean(&r.steps.join(" || "))
        ));
    }
    out
}

pub fn from_tsv(text: &str) -> Result<Vec<Record>, String> {
    let mut lines = text.lines().skip_while(|l| l.starts_with('#'));
    let ncol = match lines.next() {
        Some(HEADER) => 8,
        Some(HEADER_V1) => 7,
        _ => return Err("results.tsv: unexpected header".into()),
    };
    lines
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() != ncol {
                return Err(format!("results.tsv: bad row `{l}`"));
            }
            let [name, nprocs, verdict, secs, libs, blockers, detail] = f[..7] else {
                return Err(format!("results.tsv: bad row `{l}`"));
            };
            let steps = f.get(7).copied().unwrap_or_default();
            Ok(Record {
                name: name.to_string(),
                nprocs: nprocs.parse().map_err(|_| format!("bad nprocs in `{l}`"))?,
                verdict: Verdict::parse(verdict).ok_or_else(|| format!("bad verdict in `{l}`"))?,
                secs: secs.parse().map_err(|_| format!("bad secs in `{l}`"))?,
                libs: libs.split(',').filter(|s| !s.is_empty()).map(str::to_string).collect(),
                blockers: blockers.split(" || ").filter(|s| !s.is_empty()).map(str::to_string).collect(),
                detail: detail.to_string(),
                steps: steps.split(" || ").filter(|s| !s.is_empty()).map(str::to_string).collect(),
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tsv_round_trip() {
        let rs = vec![
            Record {
                name: "A".into(),
                nprocs: 1,
                verdict: Verdict::Refused,
                secs: 0.5,
                libs: vec!["heatsolve".into(), "savedata".into()],
                blockers: vec!["solver: savedata savescalars".into(), "feature: eigenvalue analysis".into()],
                detail: "Solver 2: x".into(),
                steps: vec![],
            },
            Record {
                name: "B".into(),
                nprocs: 2,
                verdict: Verdict::Match,
                secs: 1.25,
                libs: vec![],
                blockers: vec![],
                detail: String::new(),
                steps: vec!["part.sif: Solver 1 FAILED: Norm = 3.8E+00 RefNorm = 3.7E+00".into()],
            },
        ];
        assert_eq!(from_tsv(&to_tsv(&rs)).unwrap(), rs);
        let stamped = to_tsv_stamped(&rs, "abc1234", "2026-12-03");
        assert_eq!(from_tsv(&stamped).unwrap(), rs);
        assert_eq!(stamp_of(&stamped), Some(("abc1234".into(), "2026-12-03".into())));
        assert_eq!(stamp_of(&to_tsv(&rs)), None);
    }

    /// A results file written before the `steps` column still reads.
    #[test]
    fn reads_the_header_without_steps() {
        let text = format!("{HEADER_V1}\nA\t1\tmatch\t0.50\t\t\t\n");
        let rs = from_tsv(&text).unwrap();
        assert_eq!(rs.len(), 1);
        assert!(rs[0].steps.is_empty());
        assert!(from_tsv(&format!("{HEADER}\nA\t1\tmatch\t0.50\t\t\t\n")).is_err());
    }
}
