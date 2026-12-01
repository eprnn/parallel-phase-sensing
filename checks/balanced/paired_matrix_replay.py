#!/usr/bin/env python3
"""Replay small paired-excitation and dual-rail examples.

Run python3 -B paired_matrix_replay.py with Python 3.10+ and NumPy installed.
The examples require no input files, random seeds, network, or other packages.
This is a finite numerical check of the identities used in the proof.
"""

from functools import reduce
from itertools import product
from math import comb

import numpy as np


ATOL = 1e-10


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=ATOL)


def damped_output(state, exposed, p, theta):
    """Evolve the leading qubits and leave any trailing reference untouched."""
    dim = 2**exposed
    spectator_dim = len(state) // dim
    excitation = np.repeat([word.bit_count() for word in range(dim)], spectator_dim)
    # e^(i theta K) is the sensing rotation up to a common phase.
    phased = np.exp(1j * theta * excitation) * state
    rho_in = np.outer(phased, phased.conj())
    derivative_in = 1j * (excitation[:, None] - excitation[None, :]) * rho_in

    no_jump = np.diag([1, np.sqrt(1 - p)])
    jump = np.array([[0, np.sqrt(p)], [0, 0]])
    rho = np.zeros_like(rho_in)
    derivative = np.zeros_like(rho_in)
    for factors in product((no_jump, jump), repeat=exposed):
        kraus = np.kron(reduce(np.kron, factors), np.eye(spectator_dim))
        rho += kraus @ rho_in @ kraus.conj().T
        derivative += kraus @ derivative_in @ kraus.conj().T
    return rho, derivative


def sld_information(rho, derivative):
    close(rho, rho.conj().T)
    close(derivative, derivative.conj().T)
    close(np.trace(rho), 1)
    close(np.trace(derivative), 0)
    spectrum, basis = np.linalg.eigh(rho)
    assert spectrum.min() >= -ATOL
    derivative_basis = basis.conj().T @ derivative @ basis
    eigenvalue_sum = spectrum[:, None] + spectrum[None, :]
    sld_basis = np.zeros_like(derivative_basis)
    np.divide(2 * derivative_basis, eigenvalue_sum,
              out=sld_basis, where=eigenvalue_sum > ATOL)
    sld = basis @ sld_basis @ basis.conj().T
    close((rho @ sld + sld @ rho) / 2, derivative)
    return float(np.trace(rho @ sld @ sld).real)


def posterior_blocks(law, p):
    """Independent calculation from the excitation law and a binomial count."""
    blocks = []
    for losses in range(len(law)):
        weights = np.array([
            prior * comb(k, losses) * p**losses * (1 - p)**(k - losses)
            for k, prior in enumerate(law) if k >= losses
        ])
        mass = weights.sum()
        counts = np.arange(losses, len(law))
        if mass > 0:
            posterior = weights / mass
            mean = posterior @ counts
            information = 4 * (posterior @ (counts - mean)**2)
        else:
            information = 0.0
        blocks.append((mass, information))
    return blocks


def paired_control(law, p, theta):
    n = len(law) - 1
    dim = 2**n
    state = np.zeros(dim**2)
    for word in range(dim):
        count = word.bit_count()
        state[word * dim + word] = np.sqrt(law[count] / comb(n, count))

    rho, derivative = damped_output(state, n, p, theta)
    full_info = sld_information(rho, derivative)
    blocks = posterior_blocks(law, p)
    pair_info = sum(mass * info for mass, info in blocks)
    close(full_info, pair_info)

    # Verify the orthogonal XOR record, then group it by Hamming weight.
    # Individual words can remain coherent inside a loss-pattern block.
    patterns = [sensor ^ ref for sensor in range(dim) for ref in range(dim)]
    pattern = np.array(patterns)
    off_blocks = pattern[:, None] != pattern[None, :]
    close(rho[off_blocks], 0)
    close(derivative[off_blocks], 0)
    loss_count = np.array([mask.bit_count() for mask in patterns])
    for losses, (mass, info) in enumerate(blocks):
        index = np.ix_(loss_count == losses, loss_count == losses)
        close(np.trace(rho[index]), mass)
        close(np.trace(derivative[index]), 0)
        if mass > 0:
            close(sld_information(rho[index] / mass, derivative[index] / mass), info)

    max_mass, max_info = blocks[-1]
    close(max_mass, law[-1] * p**n)
    close(max_info, 0)
    assert 0 < max_mass < 0.02

    # Collapse every one-loss outcome to the same recorded failure symbol.
    keep = loss_count != 1
    kept_matrix = np.ix_(keep, keep)
    failure_mass, failed_branch_info = blocks[1]
    kept_dim = int(keep.sum())
    recorded = np.zeros((kept_dim + 1, kept_dim + 1), dtype=complex)
    recorded_derivative = np.zeros_like(recorded)
    recorded[:-1, :-1] = rho[kept_matrix]
    recorded[-1, -1] = 1 - np.trace(recorded)
    recorded_derivative[:-1, :-1] = derivative[kept_matrix]
    close(recorded[-1, -1], failure_mass)

    all_start_info = sld_information(recorded, recorded_derivative)
    close(all_start_info, full_info - failure_mass * failed_branch_info)
    kept_mass = 1 - failure_mass
    accepted_only = sld_information(rho[kept_matrix] / kept_mass,
                                    derivative[kept_matrix] / kept_mass)
    close(all_start_info, kept_mass * accepted_only)
    assert 0 < failure_mass < 1 and 0 < all_start_info < full_info

    print(f"Paired with preserved reference, n={n}, p={p:.2f}, theta={theta:.2f}")
    print(f"  Excitation law {law}")
    print(f"  Full SLD QFI {full_info:.12f}, conditional variance x4 {pair_info:.12f}")
    print(f"  Maximum loss mass {max_mass:.12f}, conditional QFI {max_info:.12f}")
    print(f"  Recorded one-loss failures {failure_mass:.12f}")
    print(f"  All-start QFI {all_start_info:.12f}, accepted-only QFI {accepted_only:.12f}")


def dual_rail_control(p):
    # The sensor and the logical reference are entangled. All three physical
    # qubits in the encoded state are exposed. The ideal comparison damps
    # just the sensor and preserves the logical reference.
    state = np.array([np.sqrt(0.35), 0, 0, np.sqrt(0.65)])
    rail = np.array([[0, 0], [0, 1], [1, 0], [0, 0]])
    embed = np.kron(np.eye(2), rail)
    vacuum = np.array([[1], [0], [0], [0]])
    flag_embed = np.kron(np.eye(2), vacuum)

    for theta in (0.0, 0.63):
        ideal, ideal_derivative = damped_output(state, 1, p, theta)
        actual, actual_derivative = damped_output(embed @ state, 3, p, theta)
        sensor = np.trace(ideal.reshape(2, 2, 2, 2), axis1=1, axis2=3)
        sensor_derivative = np.trace(ideal_derivative.reshape(2, 2, 2, 2),
                                     axis1=1, axis2=3)
        close(sensor_derivative, 0)
        close(actual, (1 - p) * embed @ ideal @ embed.T
              + p * flag_embed @ sensor @ flag_embed.T)
        close(actual_derivative, (1 - p) * embed @ ideal_derivative @ embed.T)
        kept = np.trace(embed.T @ actual @ embed).real
        erased = np.trace(flag_embed.T @ actual @ flag_embed).real
        close((kept, erased), (1 - p, p))
        ideal_info = sld_information(ideal, ideal_derivative)
        all_start_info = sld_information(actual, actual_derivative)
        close(all_start_info, kept * ideal_info)
        assert abs(ideal[0, 3]) > ATOL
        print(f"One signal and two memory rails, p={p:.2f}, theta={theta:.2f}")
        print(f"  Preserved mass {kept:.12f}, vacuum mass {erased:.12f}")
        print(f"  All-start QFI {all_start_info:.12f}, preserved-reference QFI {ideal_info:.12f}")


if __name__ == "__main__":
    paired_control((0.0, 0.4, 0.6), p=0.10, theta=0.0)
    paired_control((0.0, 0.1, 0.7, 0.2), p=0.10, theta=0.37)
    dual_rail_control(p=0.10)
    print("All checks passed.")
