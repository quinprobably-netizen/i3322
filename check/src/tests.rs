use super::*;
use serde_json::json;

fn qubits() -> Value {
    serde_json::from_str(include_str!("../qubits.json")).unwrap()
}

fn check(v: Value) -> Result<Vec<Q>, String> {
    scores(serde_json::from_value(v).map_err(|e| e.to_string())?)
}

#[test]
fn local_bound() {
    let mut best = None;
    for bits in 0_u32..64 {
        let project = |i: u32| json!([[(bits >> i) & 1u32]]);
        let score = check(json!({"state":[1],
            "A":[project(0),project(1),project(2)],
            "B":[project(3),project(4),project(5)]}))
        .unwrap()
        .remove(0);
        best = best.max(Some(score));
    }
    assert_eq!(best, Some(Q::zero()));
}

#[test]
fn rational_qubit_strategy() {
    // z=4/5, x=3/5, score = z² + x - 1.
    let mut v = qubits();
    let result = check(v.clone()).unwrap();
    assert_eq!(result[0], rational("-9/25").unwrap());
    assert_eq!(result[1], rational("6/25").unwrap());
    v["state"] = json!([-21, -21]);
    assert_eq!(check(v.clone()).unwrap(), result);
    v["state"] = json!([1, -1]);
    assert_eq!(check(v).unwrap()[1], rational("-24/25").unwrap());
}

#[test]
fn reject_invalid_witnesses() {
    for (path, invalid) in [
        ("/A/0/0/0", json!("9/11")),
        ("/B/2/0/1", json!("-1/2")),
        ("/state", json!([0, 0])),
        ("/state", json!([])),
        ("/state", json!([1.2, 1])),
        ("/B/1", json!([[1]])),
        ("/A/1/0/0", json!("1/0")),
        ("/A/1/0/0", json!(0.9)),
        ("/B/0/0/1", json!("3/10junk")),
        ("/A", json!([])),
    ] {
        let mut v = qubits();
        *v.pointer_mut(path).unwrap() = invalid;
        assert!(check(v).is_err(), "{path}");
    }
}

#[test]
fn decimal_rounds_down() {
    assert_eq!(lower(&rational("-1/3").unwrap()), "-0.33333333333334");
    assert_eq!(lower(&rational("1/3").unwrap()), "0.33333333333333");
}
