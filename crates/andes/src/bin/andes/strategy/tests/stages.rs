use super::*;

fn file(text: &str) -> Result<Strategy, String> {
    from_yaml(text, "s.yaml")
}

#[test]
fn the_presets_are_stage_lists() {
    let standard = parse_strategy("standard").unwrap();
    assert_eq!(standard.stages, vec![Stage::Main]);
    assert!(standard.extra_stages().is_empty());
    assert!(!standard.tune() && !standard.open() && !standard.arms());

    let advanced = parse_strategy("advanced").unwrap();
    assert_eq!(
        advanced.stages,
        vec![
            Stage::Tune,
            Stage::Main,
            Stage::Widen(Widen::semi()),
            Stage::Widen(Widen::tolerance()),
        ]
    );
    assert!(advanced.tune() && advanced.arms() && !advanced.open());
    assert_eq!(advanced.extra_stages(), vec!["tune", "widen", "widen"]);

    let open = parse_strategy("open").unwrap();
    assert_eq!(open.stages, vec![Stage::Open]);
    assert!(open.open() && !open.tune());
    for p in PRESETS {
        assert_eq!(preset(p).unwrap().warning(), None, "{p}");
    }
}

#[test]
fn a_file_with_the_advanced_stages_runs_like_the_preset() {
    let s = file(
        "strategy:\n  stages:\n    - tune\n    - main\n    - kind: widen\n      digestion: {termini: 1, min_length: 6}\n    - {kind: widen, precursor_tol: auto}\n    - {kind: chemistry, config: tier.yaml}\n",
    )
    .unwrap();
    assert!(s.check_runnable().is_ok());
    assert!(s.arms() && s.runs_stages());
    assert_eq!(s.chemistry(), Some(Some(Path::new("tier.yaml"))));
    assert!(s
        .warning()
        .is_some_and(|w| w.contains("widen and chemistry")));
    let lines = s.describe();
    assert_eq!(lines.len(), 6);
    assert!(lines[3].contains("tune sample"), "{lines:?}");
    assert!(lines[4].contains("the combiner decides"), "{lines:?}");
}

#[test]
fn tune_combines_with_open() {
    let s = file("strategy:\n  stages: [tune, open]\n").unwrap();
    assert!(s.tune() && s.open() && !s.arms());
    assert!(s.check_runnable().is_ok());
    assert_eq!(s.warning(), None);
}

#[test]
fn tune_alone_before_main_tunes_without_arms() {
    let s = file("strategy:\n  stages: [tune, main]\n").unwrap();
    assert!(s.tune() && !s.arms());
    assert!(s.check_runnable().is_ok());
}

#[test]
fn open_with_chemistry_runs_with_one_warning() {
    let s = file("strategy:\n  stages: [tune, open, chemistry]\n").unwrap();
    assert!(s.check_runnable().is_ok());
    assert!(s.open() && s.chemistry() == Some(None));
    let w = s.warning().expect("a warning");
    assert!(
        w.contains("not validated") && w.contains("open and chemistry"),
        "{w}"
    );
}

#[test]
fn a_chemistry_stage_without_config_uses_the_built_in_tier() {
    let s = file("strategy:\n  stages: [main, chemistry]\n").unwrap();
    assert_eq!(s.chemistry(), Some(None));
    assert!(s.check_runnable().is_ok());
    assert_eq!(s.warning(), None);
}

#[test]
fn widen_stages_run_as_their_own_searches_after_main() {
    let s = file(
        "strategy:\n  stages:\n    - main\n    - {kind: widen, name: semi, digestion: {termini: 1, min_length: 6}}\n    - {kind: widen, precursor_tol: auto}\n",
    )
    .unwrap();
    assert!(s.check_runnable().is_ok());
    assert!(s.runs_stages() && !s.arms());
    assert_eq!(s.widens().len(), 2);
    assert_eq!(s.warning(), None);
    assert!(
        s.describe()[0].contains("each widen stage is its own search"),
        "{:?}",
        s.describe()
    );
}

#[test]
fn widen_with_chemistry_runs_with_one_warning() {
    let s = file(
        "strategy:\n  stages:\n    - main\n    - {kind: widen, digestion: {termini: 1}}\n    - chemistry\n",
    )
    .unwrap();
    assert!(s.check_runnable().is_ok());
    let w = s.warning().expect("a warning");
    assert!(w.contains("widen and chemistry"), "{w}");
}

#[test]
fn widen_stages_that_cannot_run_yet_are_errors() {
    for text in [
        "strategy:\n  stages:\n    - tune\n    - main\n    - {kind: widen, digestion: {termini: 1, min_length: 6}}\n",
        "strategy:\n  stages:\n    - tune\n    - main\n    - {kind: widen, precursor_tol: auto}\n    - {kind: widen, digestion: {termini: 1, min_length: 6}}\n",
        "strategy:\n  stages:\n    - tune\n    - open\n    - {kind: widen, digestion: {termini: 1, min_length: 6}}\n    - {kind: widen, precursor_tol: auto}\n",
        "strategy:\n  stages:\n    - open\n    - {kind: widen, precursor_tol: 20ppm}\n",
    ] {
        let s = file(text).unwrap();
        let err = s.check_runnable().unwrap_err();
        assert!(err.contains("not executed in this release"), "{text}: {err}");
    }
}

#[test]
fn an_open_stage_after_main_is_its_own_stage_searched_last() {
    let s = file("strategy:\n  stages: [main, open]\n").unwrap();
    s.check_runnable().unwrap();
    assert!(s.open_after_main() && !s.open() && s.runs_stages());
    let w = s.warning().unwrap();
    assert!(w.contains("open after main"), "{w}");
    assert!(
        s.describe()[2].contains("mass-offset group"),
        "{:?}",
        s.describe()
    );
    let s = file(
        "strategy:\n  stages: [main, {kind: widen, digestion: {termini: 1}}, open, chemistry]\n",
    )
    .unwrap();
    s.check_runnable().unwrap();
    let s = file("strategy:\n  stages: [main, open, {kind: widen, digestion: {termini: 1}}]\n")
        .unwrap();
    let err = s.check_runnable().unwrap_err();
    assert!(err.contains("after every widen stage"), "{err}");
}

#[test]
fn malformed_strategies_are_errors() {
    for (text, expected) in [
        ("strategy:\n  stages: [main]\n  extra: 1\n", "unknown field"),
        (
            "strategy:\n  stages: [main, semi]\n",
            "unknown stage kind `semi`",
        ),
        (
            "strategy:\n  stages: [chemistry, main]\n",
            "`main` or `open`",
        ),
        ("strategy:\n  stages: []\n", "`main` or `open`"),
        ("strategy:\n  stages: [tune]\n", "`main` or `open`"),
        (
            "strategy:\n  stages: [open, main]\n",
            "`main` is the first stage",
        ),
        (
            "strategy:\n  stages: [main, tune]\n",
            "`tune` is the first stage",
        ),
        (
            "strategy:\n  stages: [main, main]\n",
            "at most one `main` stage",
        ),
        (
            "strategy:\n  stages: [tune, tune, main]\n",
            "at most one `tune` stage",
        ),
        (
            "strategy:\n  stages: [open, open]\n",
            "at most one `open` stage",
        ),
        (
            "strategy:\n  stages: [main, chemistry, chemistry]\n",
            "at most one `chemistry` stage",
        ),
        (
            "strategy:\n  mode: fixed\n  stages: [main]\n",
            "unknown field `mode`",
        ),
        (
            "strategy:\n  stages: [main, {kind: widen}]\n",
            "sets `digestion` or `precursor_tol`",
        ),
        (
            "strategy:\n  stages: [main, {kind: widen, digestion: {termini: 3}}]\n",
            "0, 1 or 2",
        ),
        (
            "strategy:\n  stages: [main, {kind: widen, digestion: {min_length: 0}}]\n",
            "at least 1",
        ),
        (
            "strategy:\n  stages: [main, {kind: widen, precursor_tol: wide}]\n",
            "strategy s.yaml",
        ),
        (
            "strategy:\n  stages: [main, {kind: chemistry, precursor_tol: 20ppm}]\n",
            "a chemistry stage takes only `config`",
        ),
        (
            "strategy:\n  stages: [{kind: main, config: x.yaml}]\n",
            "a main stage takes no settings",
        ),
        (
            "strategy:\n  stages: [{kind: tune, name: t}, main]\n",
            "a tune stage takes no settings",
        ),
        (
            "strategy:\n  stages: [{kind: open, precursor_tol: 20ppm}]\n",
            "open stage takes no settings",
        ),
    ] {
        let err = file(text).unwrap_err();
        assert!(err.contains(expected), "{text}: {err}");
    }
}

#[test]
fn an_unknown_preset_that_is_not_a_file_names_the_presets() {
    let err = parse_strategy("thorough").unwrap_err();
    assert!(err.contains("standard, advanced, open"), "{err}");
}

#[test]
fn widen_stage_names_are_unique_file_names() {
    let err = file(
        "strategy:\n  stages: [main, {kind: widen, name: semi, digestion: {termini: 1}}, \
         {kind: widen, name: semi, precursor_tol: 50ppm}]\n",
    )
    .unwrap_err();
    assert!(err.contains("two widen stages are named `semi`"), "{err}");
    let err = file(
        "strategy:\n  stages: [main, {kind: widen, digestion: {termini: 1}}, \
         {kind: widen, name: widen1, precursor_tol: 50ppm}]\n",
    )
    .unwrap_err();
    assert!(
        err.contains("named `widen1`"),
        "a default name counts: {err}"
    );
    let err =
        file("strategy:\n  stages: [main, {kind: widen, name: a/b, digestion: {termini: 1}}]\n")
            .unwrap_err();
    assert!(err.contains("part of a file name"), "{err}");
    for taken in ["main", "open", "novo"] {
        let err = file(&format!(
            "strategy:\n  stages: [main, {{kind: widen, name: {taken}, digestion: {{termini: 1}}}}]\n"
        ))
        .unwrap_err();
        assert!(err.contains("the name of another stage"), "{err}");
    }
    let ok = file(
        "strategy:\n  stages: [main, {kind: widen, digestion: {termini: 1}}, \
         {kind: widen, precursor_tol: 50ppm}]\n",
    )
    .unwrap();
    assert_eq!(ok.widen_names(), vec!["widen1", "widen2"]);
}

#[test]
fn a_novo_stage_runs_after_a_main_stage_and_not_without_one() {
    let s = file("strategy:\n  stages: [main, novo]\n").unwrap();
    assert_eq!(s.stages, vec![Stage::Main, Stage::Novo { config: None }]);
    assert_eq!(s.extra_stages(), vec!["novo"]);
    let lines = s.describe();
    assert!(lines[2].contains("de novo decoder"), "{lines:?}");
    s.check_runnable().unwrap();
    assert!(s.runs_stages(), "the novo stage is its own search");
    assert_eq!(s.novo(), Some(None));

    let alone = file("strategy:\n  stages: [open, novo]\n").unwrap();
    let err = alone.check_runnable().unwrap_err();
    assert!(err.contains("needs a main stage"), "{err}");

    let with_config =
        file("strategy:\n  stages: [main, {kind: novo, config: beam.yaml}]\n").unwrap();
    assert_eq!(
        with_config.stages[1],
        Stage::Novo {
            config: Some(PathBuf::from("beam.yaml"))
        }
    );
    assert!(with_config.describe()[2].contains("beam.yaml"));
}

#[test]
fn no_preset_has_a_novo_stage() {
    for p in PRESETS {
        let preset = preset(p).unwrap();
        assert!(
            !preset
                .stages
                .iter()
                .any(|s| matches!(s, Stage::Novo { .. })),
            "the {p} preset enables novo before the gate decided it"
        );
        assert!(preset.check_runnable().is_ok(), "{p}");
    }
}

#[test]
fn a_novo_stage_takes_only_a_config() {
    for extra in [
        "name: late",
        "digestion: {termini: 1}",
        "precursor_tol: 50ppm",
    ] {
        let err = file(&format!(
            "strategy:\n  stages: [main, {{kind: novo, {extra}}}]\n"
        ))
        .unwrap_err();
        assert!(err.contains("a novo stage takes only `config`"), "{err}");
    }
    let err = file("strategy:\n  stages: [main, novo, novo]\n").unwrap_err();
    assert!(err.contains("at most one `novo` stage"), "{err}");
}

#[test]
fn an_unknown_stage_kind_names_novo_among_the_kinds() {
    let err = file("strategy:\n  stages: [main, denovo]\n").unwrap_err();
    assert!(err.contains("chemistry or novo"), "{err}");
}

#[test]
fn the_arms_of_the_tune_sample_carry_the_names_of_their_stages() {
    let advanced = preset("advanced").unwrap();
    assert_eq!(
        advanced.arm_names(),
        Some(["semi".to_string(), "tolerance".to_string()])
    );
    let named = file(
        "strategy:\n  stages:\n    - tune\n    - main\n    - {kind: widen, name: semi_custom, digestion: {termini: 1, min_length: 6}}\n    - {kind: widen, name: wide_custom, precursor_tol: auto}\n",
    )
    .unwrap();
    named.check_runnable().unwrap();
    assert_eq!(
        named.arm_names(),
        Some(["semi_custom".to_string(), "wide_custom".to_string()])
    );
    let untuned =
        file("strategy:\n  stages: [main, {kind: widen, precursor_tol: 50ppm}]\n").unwrap();
    assert_eq!(untuned.arm_names(), None);
}
