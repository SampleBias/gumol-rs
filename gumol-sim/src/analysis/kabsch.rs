// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Kabsch alignment of a named set of atoms.
//!
//! The fit removes translation and rotation. A pure rigid motion therefore has
//! RMSD zero. The structural RMSD is unweighted. Coordinates are the stored
//! positions, not minimum images, so the selection has to be one unwrapped
//! molecule. See Kabsch, Acta Cryst. A32, 922–923 (1976).

use gumol_core::{Matrix3, Vector3D};

use super::AnalysisError;

/// Fitted mobile coordinates and the RMSD in Å.
pub struct Alignment {
    /// Mobile coordinates after the optimal translation and rotation.
    pub coordinates: Vec<Vector3D>,
    /// Root-mean-square distance to the reference, in Å.
    pub rmsd: f64,
}

/// Align `mobile` onto `reference`. Both slices are the same atoms in the same order.
pub fn align(mobile: &[Vector3D], reference: &[Vector3D]) -> Result<Alignment, AnalysisError> {
    if mobile.len() != reference.len() || mobile.is_empty() {
        return Err(AnalysisError::new(
            "Kabsch fit needs the same non-empty atom list in both structures",
        ));
    }
    let mobile_center = centroid(mobile);
    let reference_center = centroid(reference);
    let mobile_c: Vec<Vector3D> = mobile.iter().map(|point| *point - mobile_center).collect();
    let reference_c: Vec<Vector3D> =
        reference.iter().map(|point| *point - reference_center).collect();
    let rotation = rotation_onto(&mobile_c, &reference_c);
    let coordinates = mobile_c
        .iter()
        .map(|point| rotation * *point + reference_center)
        .collect::<Vec<_>>();
    let mut residual = 0.0;
    for (fitted, target) in coordinates.iter().zip(&reference_c) {
        residual += (*fitted - reference_center - *target).norm2();
    }
    Ok(Alignment {
        coordinates,
        rmsd: (residual / mobile.len() as f64).sqrt(),
    })
}

fn centroid(points: &[Vector3D]) -> Vector3D {
    let mut center = Vector3D::zero();
    for point in points {
        center += *point;
    }
    center / points.len() as f64
}

/// Rotation that maps centered mobile coordinates onto centered reference coordinates.
fn rotation_onto(mobile: &[Vector3D], reference: &[Vector3D]) -> Matrix3 {
    let mut covariance = [[0.0; 3]; 3];
    for (mobile, reference) in mobile.iter().zip(reference) {
        for row in 0..3 {
            for column in 0..3 {
                covariance[row][column] += reference[row] * mobile[column];
            }
        }
    }
    let (mut left, singular, mut right) = svd(covariance);
    let mut rotation = matmul(left, transpose(right));
    if determinant(rotation) < 0.0 {
        let axis = smallest_axis(&singular);
        for row in 0..3 {
            left[row][axis] = -left[row][axis];
        }
        rotation = matmul(left, transpose(right));
        if determinant(rotation) < 0.0 {
            for row in 0..3 {
                right[row][axis] = -right[row][axis];
            }
            rotation = matmul(left, transpose(right));
        }
    }
    Matrix3::new(rotation)
}

fn smallest_axis(singular: &[f64; 3]) -> usize {
    let mut axis = 0;
    for index in 1..3 {
        if singular[index] < singular[axis] {
            axis = index;
        }
    }
    axis
}

/// Singular vectors of a 3×3 matrix. Columns of `left` and `right` are the
/// vectors, and `covariance ≈ left * diag(singular) * right^T`.
fn svd(covariance: [[f64; 3]; 3]) -> ([[f64; 3]; 3], [f64; 3], [[f64; 3]; 3]) {
    let normal = matmul(transpose(covariance), covariance);
    let (right, eigenvalues) = jacobi(normal);
    let mut singular = [0.0; 3];
    for index in 0..3 {
        singular[index] = eigenvalues[index].max(0.0).sqrt();
    }
    let mut left = [[0.0; 3]; 3];
    for column in 0..3 {
        if singular[column] > 1.0e-12 {
            let mapped = mul_vec(covariance, column_of(right, column));
            for row in 0..3 {
                left[row][column] = mapped[row] / singular[column];
            }
        }
    }
    complete_basis(&mut left);
    (left, singular, right)
}

fn complete_basis(left: &mut [[f64; 3]; 3]) {
    for column in 0..3 {
        let mut norm = 0.0;
        for row in 0..3 {
            norm += left[row][column] * left[row][column];
        }
        if norm > 1.0e-16 {
            let scale = 1.0 / norm.sqrt();
            for row in 0..3 {
                left[row][column] *= scale;
            }
            continue;
        }
        let other = (column + 1) % 3;
        let another = (column + 2) % 3;
        let a = column_of(*left, other);
        let b = column_of(*left, another);
        let cross = [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ];
        let mut cross_norm = 0.0;
        for value in cross {
            cross_norm += value * value;
        }
        if cross_norm < 1.0e-16 {
            left[column][column] = 1.0;
        } else {
            let scale = 1.0 / cross_norm.sqrt();
            for row in 0..3 {
                left[row][column] = cross[row] * scale;
            }
        }
    }
}

fn jacobi(mut matrix: [[f64; 3]; 3]) -> ([[f64; 3]; 3], [f64; 3]) {
    let mut vectors = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..32 {
        let mut pivot = 0.0;
        let mut pair = (0, 1);
        for left in 0..3 {
            for right in (left + 1)..3 {
                let value = matrix[left][right].abs();
                if value > pivot {
                    pivot = value;
                    pair = (left, right);
                }
            }
        }
        if pivot < 1.0e-15 {
            break;
        }
        let (p, q) = pair;
        let tau = (matrix[q][q] - matrix[p][p]) / (2.0 * matrix[p][q]);
        let tangent = if tau >= 0.0 {
            1.0 / (tau + (1.0 + tau * tau).sqrt())
        } else {
            -1.0 / (-tau + (1.0 + tau * tau).sqrt())
        };
        let cosine = 1.0 / (1.0 + tangent * tangent).sqrt();
        let sine = tangent * cosine;
        let app = matrix[p][p];
        let aqq = matrix[q][q];
        let apq = matrix[p][q];
        matrix[p][p] = cosine * cosine * app - 2.0 * sine * cosine * apq + sine * sine * aqq;
        matrix[q][q] = sine * sine * app + 2.0 * sine * cosine * apq + cosine * cosine * aqq;
        matrix[p][q] = 0.0;
        matrix[q][p] = 0.0;
        for row in 0..3 {
            if row == p || row == q {
                continue;
            }
            let arp = matrix[row][p];
            let arq = matrix[row][q];
            matrix[row][p] = cosine * arp - sine * arq;
            matrix[p][row] = matrix[row][p];
            matrix[row][q] = sine * arp + cosine * arq;
            matrix[q][row] = matrix[row][q];
        }
        for row in 0..3 {
            let vip = vectors[row][p];
            let viq = vectors[row][q];
            vectors[row][p] = cosine * vip - sine * viq;
            vectors[row][q] = sine * vip + cosine * viq;
        }
    }
    (vectors, [matrix[0][0], matrix[1][1], matrix[2][2]])
}

fn transpose(matrix: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut result = [[0.0; 3]; 3];
    for row in 0..3 {
        for column in 0..3 {
            result[row][column] = matrix[column][row];
        }
    }
    result
}

fn matmul(left: [[f64; 3]; 3], right: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut result = [[0.0; 3]; 3];
    for row in 0..3 {
        for column in 0..3 {
            for shared in 0..3 {
                result[row][column] += left[row][shared] * right[shared][column];
            }
        }
    }
    result
}

fn column_of(matrix: [[f64; 3]; 3], column: usize) -> [f64; 3] {
    [matrix[0][column], matrix[1][column], matrix[2][column]]
}

fn mul_vec(matrix: [[f64; 3]; 3], vector: [f64; 3]) -> [f64; 3] {
    let mut result = [0.0; 3];
    for row in 0..3 {
        for column in 0..3 {
            result[row] += matrix[row][column] * vector[column];
        }
    }
    result
}

fn determinant(matrix: [[f64; 3]; 3]) -> f64 {
    Matrix3::new(matrix).determinant()
}
