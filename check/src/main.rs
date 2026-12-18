//! Exact lower bounds for I3322 from real, diagonal bipartite witnesses.
use num_bigint::BigInt as Z;
use num_rational::BigRational as Q;
use num_traits::{Signed, Zero};
use serde::Deserialize;
use serde_json::Value;
use std::{env, fs, process::ExitCode};

type Matrix = Vec<Vec<Q>>;
const C: [[i32; 3]; 3] = [[1, 1, 1], [1, 1, -1], [1, -1, 0]];

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Input {
    state: Vec<serde_json::Number>,
    #[serde(rename = "A")]
    a: [Vec<Vec<Value>>; 3],
    #[serde(rename = "B")]
    b: [Vec<Vec<Value>>; 3],
}

fn rational(s: &str) -> Result<Q, String> {
    let (p, q) = s.split_once('/').unwrap_or((s, "1"));
    let int = |t: &str| {
        t.parse::<Z>()
            .map_err(|_| format!("expected integer, got {t:?}"))
    };
    let q = int(q)?;
    if !q.is_positive() {
        return Err("expected positive denominator".into());
    }
    Ok(Q::new(int(p)?, q))
}

fn projector(rows: Vec<Vec<Value>>, d: usize) -> Result<Matrix, String> {
    if rows.len() != d || rows.iter().any(|row| row.len() != d) {
        return Err(format!("expected a {d} by {d} matrix"));
    }
    let m = rows
        .into_iter()
        .map(|row| {
            row.into_iter()
                .map(|v| match v {
                    Value::Number(n) => rational(&n.to_string()),
                    Value::String(s) => rational(&s),
                    _ => Err("expected an integer or a rational string".into()),
                })
                .collect()
        })
        .collect::<Result<Matrix, String>>()?;
    for i in 0..d {
        for j in 0..i {
            if m[i][j] != m[j][i] {
                return Err(format!("asymmetric at ({i},{j})"));
            }
        }
        let mut squared = vec![Q::zero(); d];
        for (k, x) in m[i].iter().enumerate().filter(|(_, x)| !x.is_zero()) {
            for (j, y) in m[k].iter().enumerate().filter(|(_, y)| !y.is_zero()) {
                squared[j] += x * y;
            }
        }
        if squared != m[i] {
            return Err(format!("not idempotent at row {i}"));
        }
    }
    Ok(m)
}

// Increasing prefixes retain the largest Schmidt amplitudes. Compressing a
// projector to a principal submatrix gives a valid binary effect, even when
// it is no longer a projector. Each row is a distinct achievable strategy.
fn scores(input: Input) -> Result<Vec<Q>, String> {
    let s = input
        .state
        .iter()
        .map(|n| {
            n.to_string()
                .parse::<Z>()
                .map_err(|_| "state entries must be integers")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let d = s.len();
    if s.iter().all(Zero::is_zero) {
        return Err("zero or empty state".into());
    }
    let side = |name, data: [Vec<Vec<Value>>; 3]| {
        data.into_iter()
            .enumerate()
            .map(|(k, m)| projector(m, d).map_err(|e| format!("{name}{}: {e}", k + 1)))
            .collect::<Result<Vec<_>, _>>()
    };
    let a = side("A", input.a)?;
    let b = side("B", input.b)?;
    let mut order: Vec<_> = (0..d).collect();
    order.sort_by_key(|&i| std::cmp::Reverse(s[i].abs()));
    let mut norm = Z::zero();
    let mut total = Q::zero();
    let mut results = Vec::new();
    for (k, &i) in order.iter().enumerate() {
        let w = &s[i] * &s[i];
        norm += &w;
        total -= (&a[0][i][i] + &a[0][i][i] + &a[1][i][i] + &b[0][i][i]) * w;
        // <psi|A tensor B|psi> = sum_ij s_i s_j A_ij B_ij / norm.
        for &j in &order[..=k] {
            let mut coeff = Q::zero();
            for (x, row) in C.iter().enumerate() {
                for (y, &sign) in row.iter().enumerate() {
                    if sign == 0 || a[x][i][j].is_zero() || b[y][i][j].is_zero() {
                        continue;
                    }
                    let term = &a[x][i][j] * &b[y][i][j];
                    if sign > 0 {
                        coeff += term;
                    } else {
                        coeff -= term;
                    }
                }
            }
            if !coeff.is_zero() {
                let weight = &s[i] * &s[j];
                total += coeff * if i == j { weight } else { weight * 2 };
            }
        }
        results.push(&total / &norm);
    }
    Ok(results)
}

// Round toward minus infinity so even the printed decimal is a lower bound.
fn lower(q: &Q) -> String {
    let scale = Z::from(10).pow(14);
    let units = (q * &scale).floor().to_integer();
    format!(
        "{}{}.{:014}",
        if units.is_negative() { "-" } else { "" },
        units.abs() / &scale,
        units.abs() % scale
    )
}

fn run() -> Result<(), String> {
    let mut args = env::args().skip(1);
    let path = args
        .next()
        .ok_or("usage: i3322-check FILE [--curve] [--above P/Q]")?;
    let mut curve = false;
    let mut threshold = None;
    while let Some(flag) = args.next() {
        match flag.as_str() {
            "--curve" => curve = true,
            "--above" => threshold = Some(rational(&args.next().ok_or("missing threshold")?)?),
            _ => return Err(format!("unknown argument {flag}")),
        }
    }
    let raw = fs::read(&path).map_err(|e| format!("{path}: {e}"))?;
    let values = scores(serde_json::from_slice(&raw).map_err(|e| e.to_string())?)?;
    let last = values.last().unwrap();
    if curve {
        println!("dimension,score_floor");
        for (k, q) in values.iter().enumerate() {
            println!("{},{}", k + 1, lower(q));
        }
    } else {
        println!(
            "dimension {}\nscore >= {}\nexact {}",
            values.len(),
            lower(last),
            last
        );
    }
    if let Some(t) = threshold
        && last <= &t
    {
        return Err(format!("score does not exceed {t}"));
    }
    Ok(())
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests;
