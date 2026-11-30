// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
//! BSD GEMINI vector contract; explicit source-order compatibility profile.
use crate::{Result, err};
use serde_json::{Value, json};
use std::collections::HashSet;
#[derive(Debug, Clone)]
pub enum Prior {
    Scalar(f64),
    Vector {
        names: Option<Vec<String>>,
        values: Vec<f64>,
    },
}
impl Prior {
    pub fn parse(
        o: &serde_json::Map<String, Value>,
        key: &str,
        default: f64,
        positive: bool,
    ) -> Result<Self> {
        let Some(v) = o.get(key) else {
            return Ok(Self::Scalar(default));
        };
        let number = |v: &Value| {
            v.as_f64()
                .filter(|x| x.is_finite() && (!positive || *x > 0.))
                .ok_or_else(|| err("PriorDomain", key))
        };
        if v.is_number() {
            return Ok(Self::Scalar(number(v)?));
        }
        let o = v.as_object().ok_or_else(|| err("PriorShape", key))?;
        if o.keys().any(|k| k != "names" && k != "values") {
            return Err(err("PriorShape", key));
        }
        let values = o
            .get("values")
            .and_then(Value::as_array)
            .filter(|v| !v.is_empty())
            .ok_or_else(|| err("PriorShape", key))?
            .iter()
            .map(number)
            .collect::<Result<Vec<_>>>()?;
        let names = match o.get("names") {
            None | Some(Value::Null) => None,
            Some(x) => {
                let a = x
                    .as_array()
                    .filter(|a| a.len() == values.len())
                    .ok_or_else(|| err("PriorNames", key))?;
                let mut seen = HashSet::new();
                Some(
                    a.iter()
                        .map(|v| {
                            let s = v
                                .as_str()
                                .filter(|s| !s.is_empty())
                                .ok_or_else(|| err("PriorNames", key))?;
                            if !seen.insert(s) {
                                return Err(err("PriorDuplicateName", key));
                            }
                            Ok(s.into())
                        })
                        .collect::<Result<Vec<_>>>()?,
                )
            }
        };
        Ok(Self::Vector { names, values })
    }
    pub fn is_vector(&self) -> bool {
        matches!(self, Self::Vector { .. })
    }
    pub fn json(&self) -> Value {
        match self {
            Self::Scalar(v) => json!(v),
            Self::Vector { names, values } => json!({"names":names,"values":values}),
        }
    }
    pub fn named(&self, ids: &[String], key: &str, exact: bool) -> Result<Vec<f64>> {
        match self {
            Self::Scalar(v) => Ok(vec![*v; ids.len()]),
            Self::Vector { values, .. } if values.len() == 1 => Ok(vec![values[0]; ids.len()]),
            Self::Vector { names, values } => {
                if exact && values.len() != ids.len() {
                    return Err(err("PriorLength", key));
                }
                let names = names.as_ref().ok_or_else(|| err("PriorNames", key))?;
                ids.iter()
                    .map(|id| {
                        names
                            .iter()
                            .position(|s| s == id)
                            .map(|i| values[i])
                            .ok_or_else(|| err("PriorMissingName", format!("{key}:{id}")))
                    })
                    .collect()
            }
        }
    }
    pub fn positional(&self, n: usize, key: &str) -> Result<Vec<f64>> {
        match self {
            Self::Scalar(v) => Ok(vec![*v; n]),
            Self::Vector { values, .. } if values.len() == 1 => Ok(vec![values[0]; n]),
            Self::Vector { values, .. } if values.len() == n => Ok(values.clone()),
            _ => Err(err("PriorLength", key)),
        }
    }
    pub fn stored_shape(&self, samples: &[String]) -> (Vec<String>, Vec<f64>) {
        match self {
            Self::Vector {
                names: Some(names),
                values,
            } if values.len() > 1 => (names.clone(), values.clone()),
            Self::Scalar(v) => (samples.to_vec(), vec![*v; samples.len()]),
            Self::Vector { values, .. } => (samples.to_vec(), vec![values[0]; samples.len()]),
        }
    }
}
#[derive(Debug, Clone)]
pub struct Resolved {
    pub shape_initial: Vec<f64>,
    pub shape_names: Vec<String>,
    pub shape_update: Vec<f64>,
    pub mean_x: Vec<f64>,
    pub sd_x: Vec<f64>,
    pub mean_xx: Vec<f64>,
    pub sd_xx: Vec<f64>,
    pub mean_y: Vec<f64>,
    pub sd_y: Vec<f64>,
    pub mean_s: Vec<f64>,
    pub sd_s: Vec<f64>,
}
