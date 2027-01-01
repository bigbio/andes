//! The MS1 survey scans on either side of an MS2 scan. A value read from both is interpolated
//! linearly in time; when only one of them exists, it counts alone.

#[derive(Debug, Clone, Copy)]
pub struct Survey<'a> {
    pub rt: f64,
    pub peaks: &'a [(f64, f32)],
    pub detection_limit: f32,
}

#[derive(Debug, Clone, Copy)]
pub struct Bracket<'a> {
    pub rt: f64,
    pub before: Option<Survey<'a>>,
    pub after: Option<Survey<'a>>,
}

impl<'a> Bracket<'a> {
    pub fn weighted(&self) -> impl Iterator<Item = (Survey<'a>, f64)> {
        let before = match (self.before, self.after) {
            (Some(b), Some(a)) if a.rt > b.rt => ((a.rt - self.rt) / (a.rt - b.rt)).clamp(0.0, 1.0),
            (Some(_), Some(_)) => 0.5,
            (Some(_), None) => 1.0,
            (None, _) => 0.0,
        };
        [(self.before, before), (self.after, 1.0 - before)]
            .into_iter()
            .filter(|&(_, weight)| weight > 0.0)
            .filter_map(|(survey, weight)| Some((survey?, weight)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn weights(before: Option<f64>, after: Option<f64>, rt: f64) -> Vec<(f64, f64)> {
        let survey = |rt: f64| Survey {
            rt,
            peaks: &[],
            detection_limit: 0.0,
        };
        let bracket = Bracket {
            rt,
            before: before.map(survey),
            after: after.map(survey),
        };
        bracket.weighted().map(|(s, w)| (s.rt, w)).collect()
    }

    #[test]
    fn surveys_weigh_by_their_closeness_in_time() {
        assert_eq!(
            weights(Some(10.0), Some(20.0), 12.5),
            [(10.0, 0.75), (20.0, 0.25)]
        );
        assert_eq!(weights(Some(10.0), Some(20.0), 10.0), [(10.0, 1.0)]);
    }

    #[test]
    fn a_single_survey_carries_the_whole_weight() {
        assert_eq!(weights(Some(10.0), None, 15.0), [(10.0, 1.0)]);
        assert_eq!(weights(None, Some(20.0), 15.0), [(20.0, 1.0)]);
        assert!(weights(None, None, 15.0).is_empty());
    }
}
