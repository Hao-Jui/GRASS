# Disposable evidence tooling (IL math study): inserts timer calls into a scratch copy of HEAD b0487f1.
# Usage: python3 -I instrument.py <scratch tree>. Each entry asserts its anchor text on the stated line.
import sys, pathlib
root = pathlib.Path(sys.argv[1])
P = 'src/qnm/potential/potential_qnm_mod.f90'
G = 'src/perturbation/perturbation_grid_mod.f90'
M = 'src/qnm/qnm_mode_mod.f90'
T = 'tests/qnm/test_potential_qnm.f90'
U = '  use study_clock_mod, only: tick, tock, study_report\n'
E = [  # file, line, anchor, 'b'efore/'a'fter, text
 (P, 24, 'implicit none', 'b', U), (G, 11, 'implicit none', 'b', U),
 (T, 192, "call test_summary('potential_qnm')", 'b', "  call study_report('end')\n"),
 (P, 598, 'setup%status = NEUTRAL_BAD_INPUT', 'a', 'call tick(20)\n'),
 (P, 669, 'call prepare_surface_points', 'b', 'call tick(25)\n'), (P, 669, 'call prepare_surface_points', 'a', 'call tock(25)\n'),
 (P, 682, 'call prepare_potential_form', 'b', 'call tock(20)\n'),
 (P, 523, 'cowling=.true., pencil=exact', 'b', 'call tick(27)\n'),
 (P, 524, 'pencil_dlambda=exact_dlambda', 'a', 'call tock(27)\n'),
 (P, 873, 'Admission at every fluid grid', 'b', 'call tick(1); call tick(2)\n'),
 (P, 911, 'if (present(margin)) margin = min_margin', 'b', 'call tock(2)\n'),
 (P, 924, 'if (only_pencil) then', 'b', 'call tock(1)\n'),
 (P, 930, 'call finish_evaluation()', 'b', 'call tick(14)\n'), (P, 930, 'call finish_evaluation()', 'a', 'call tock(14)\n'),
 (P, 1353, 'call quadratic_block_terms', 'b', 'call tick(21)\n'), (P, 1353, 'call quadratic_block_terms', 'a', 'call tock(21)\n'),
 (P, 1361, 'np = -1', 'b', 'call tick(22)\n'),
 (P, 1369, 'if (allocated(setup%point_x) .and. np > 0) then', 'b', 'call tock(22); call tick(23)\n'),
 (P, 1382, 'do j = 1, n_mu', 'b', 'call tock(23); call tick(24)\n'),
 (P, 1390, 'setup%poles = max(np, 0)', 'b', 'call tock(24)\n'),
 (P, 1689, 'call quadratic_block_value', 'b', 'call tick(3)\n'),
 (P, 1742, 'if (allocated(setup%point_matter)) then', 'b', 'call tock(3); call tick(4)\n'),
 (P, 1746, 'call assemble_qnm_metric_band', 'b', 'call tock(4); call tick(5)\n'),
 (P, 1747, 'matter_block=nodes', 'a', 'call tock(5)\n'),
 (P, 1763, 'allocate(u_jets', 'b', 'call tick(11)\n'),
 (P, 1769, 'if (with_derivative) then', 'b', 'call tock(11); call tick(15)\n'),
 (P, 1789, 'if (with_second) then', 'b', 'if (with_derivative) call tock(15)\ncall tick(16)\n'),
 (P, 1808, 'if (allocated(blocks)) deallocate(blocks)', 'b', 'if (with_second) call tock(16)\n'),
 (P, 1810, 'allocate(outputs(3,nt), S(nt,nt))', 'b', 'call tick(13)\n'),
 (P, 1896, 'status = NEUTRAL_OK', 'a', 'call tock(13)\n'),
 (G, 783, 'rhs(row,:) = rhs(row,:)/row_scale(row)', 'a', 'call tick(6)\n'),
 (G, 812, 'call factor_block_tridiagonal', 'b', 'call tock(6); call tick(7)\n'), (G, 812, 'call factor_block_tridiagonal', 'a', 'call tock(7)\n'),
 (G, 818, 'allocate(solution(n,1)', 'b', 'call tick(8)\n'),
 (G, 828, 'if (inverse_norm /= 0._wp) rcond', 'b', 'call tock(8)\n'),
 (G, 840, 'call apply_block_inverse(rows, block_first, rhs, .false.)', 'b', 'call tick(9)\n'),
 (G, 840, 'call apply_block_inverse(rows, block_first, rhs, .false.)', 'a', 'call tock(9)\n'),
 (G, 844, 'call subtract_block_product', 'b', 'call tick(10)\n'), (G, 845, 'metric_residual = norm2', 'a', 'call tock(10)\n'),
 (G, 908, "call zgemm('N', 'N', size_b, size_b, size_previous", 'b', 'call tick(17)\n'),
 (G, 909, 'size_previous, one, rows(b)%diagonal, size_b)', 'a', 'call tock(17)\n'),
 (G, 911, 'call zgetrf', 'b', 'call tick(18)\n'), (G, 911, 'call zgetrf', 'a', 'call tock(18)\n'),
 (G, 916, "if (b < nb) call zgetrs('N'", 'b', 'call tick(19)\n'), (G, 917, 'rows(b)%upper, size_b, info)', 'a', 'call tock(19)\n'),
 (M, 1070, 'accepted = .false.; at_floor = .false.', 'a', 'call tick(31)\n'),
 (M, 1091, 'estimate = abs(step)/abs(omega)', 'a',
  "write(*,'(A,I3,5ES25.16)') 'STUDY_CERT', k, omega, mu, estimate\n"),
 (M, 1095, 'call smallest_qnm_eigenvalue(pencil, gram, mu, vector, isolation, st)', 'b', 'call tock(31)\n'),
 (M, 1345, 'info%held_out = gap', 'a', "write(*,'(A,I4,2ES12.4)') 'STUDY_HERMITE', count, gap, guard_condition\n"),
 (M, 1291, 'cached = survey%cached', 'b', 'call tick(30)\n'),
 (M, 1366, 'end subroutine solve_hermite_models', 'b', 'call tock(30)\n'),
]
Q = 'src/qnm/qnm_tensor_grid_mod.f90'
E += [
 (Q, 403, 'if (to_blocks) then', 'b', 'call tick(33)\n'),
 (Q, 425, 'if (present(radial_block)) then', 'b', 'call tock(33)\n'),
 (Q, 467, 'do i = 2, last_i', 'b', 'call tick(34)\n'),
 (Q, 505, 'if (to_blocks) then', 'b', "call tock(34)\nif (to_blocks .and. given .and. .not. study_fill_done) then\n  block\n    integer :: nd, nl, nu, rowmax, rr\n    integer(8) :: total\n    nd = 0; nl = 0; nu = 0; rowmax = 0; total = 0\n    do b = 1, nb\n      nd = nd+count(blocks(b)%diagonal /= 0._wp); total = total+size(blocks(b)%diagonal)\n      if (b > 1) then\n        nl = nl+count(blocks(b)%lower /= 0._wp); total = total+size(blocks(b)%lower)\n      end if\n      if (b < nb) then\n        nu = nu+count(blocks(b)%upper /= 0._wp); total = total+size(blocks(b)%upper)\n        do rr = 1, size(blocks(b)%upper,1)\n          rowmax = max(rowmax, count(blocks(b)%upper(rr,:) /= 0._wp))\n        end do\n      end if\n    end do\n    write(*,'(A,3I10,I12,I5)') 'STUDY_FILL nnz diagonal, lower, upper, stored, max upper row nnz', nd, nl, nu, total, rowmax\n    nd = 0; nl = 0; nu = 0; rowmax = 0\n    do b = 1, nb\n      nd = nd+count(abs(blocks(b)%diagonal) > 1.e-13_wp*maxval(abs(blocks(b)%diagonal)))\n      if (b > 1) nl = nl+count(abs(blocks(b)%lower) > 1.e-13_wp*maxval(abs(blocks(b)%diagonal)))\n      if (b < nb) then\n        nu = nu+count(abs(blocks(b)%upper) > 1.e-13_wp*maxval(abs(blocks(b)%diagonal)))\n        do rr = 1, size(blocks(b)%upper,1)\n          rowmax = max(rowmax, count(abs(blocks(b)%upper(rr,:)) > 1.e-13_wp*maxval(abs(blocks(b)%diagonal))))\n        end do\n      end if\n    end do\n    write(*,'(A,3I10,I5,ES11.3)') 'STUDY_FILL above 1e-13 of the block diagonal max: diagonal, lower, upper, max upper row; max |jet 5 block|/max |block| last node', nd, nl, nu, rowmax, &\n      maxval(abs(block(:,:,5)))/maxval(abs(block))\n    write(*,'(A,I6,ES11.3)') 'STUDY_JET5 nodes above 1e-14, largest ratio among the others ', study_jet5_nodes, study_jet5_max\n    study_fill_done = .true.\n  end block\nend if\ncall tick(35)\n"),
 (Q, 517, 'status = NEUTRAL_OK', 'b', 'call tock(35)\n'),
 (Q, 479, 'do jj = 1, n_mu', 'b', 'study_node_skip = study_skip_jet5 .and. maxval(abs(block(:,:,5))) <= 1.e-14_wp*maxval(abs(block))\n'),
 (Q, 488, 'if (all(jet_map == 0._wp)) cycle', 'b', 'if (study_node_skip .and. jj /= j .and. ii /= i) cycle\n'),
 (G, 825, 'call apply_block_inverse(rows, block_first, solution, kase == 2)', 'b', 'call tick(36)\n'),
 (G, 825, 'call apply_block_inverse(rows, block_first, solution, kase == 2)', 'a', 'call tock(36)\n'),
 (Q, 478, 'status = NEUTRAL_BAD_INPUT', 'b', "if (.not. study_fill_done) then\n  if (maxval(abs(block(:,:,5))) > 1.e-14_wp*maxval(abs(block))) then\n    study_jet5_nodes = study_jet5_nodes+1\n    write(*,'(A,2I5,ES11.3)') 'STUDY_JET5 node i, j, max |jet 5|/max |block| ', i, j, maxval(abs(block(:,:,5)))/maxval(abs(block))\n  end if\n  study_jet5_max = max(study_jet5_max, merge(0._wp, maxval(abs(block(:,:,5)))/maxval(abs(block)), maxval(abs(block(:,:,5))) > 1.e-14_wp*maxval(abs(block))))\nend if\n"),
]
files = {}
for f, line, anchor, where, text in E:
    files.setdefault(f, []).append((line, anchor, where, text))
for f, items in files.items():
    lines = (root/f).read_text().splitlines(keepends=True)
    out = {}
    for line, anchor, where, text in items:
        assert anchor in lines[line-1], (f, line, anchor, lines[line-1])
        out.setdefault((line, where), []).append(text)
    new = []
    for n, l in enumerate(lines, 1):
        new += out.get((n, 'b'), []); new.append(l); new += out.get((n, 'a'), [])
    (root/f).write_text(''.join(new))
# qnm_mode_mod: module-level use
p = root/Q; s = p.read_text(); k = s.index('  implicit none'); p.write_text(s[:k]+'  use study_clock_mod, only: tick, tock, study_skip_jet5, study_node_skip\n'+s[k:]+'')
s = p.read_text(); k = s.index('contains'); p.write_text(s[:k]+'  logical :: study_fill_done = .false.\n  integer :: study_jet5_nodes = 0\n  real(wp) :: study_jet5_max = 0._wp\n'+s[k:])
p = root/T; s = p.read_text(); k = s.index('  use '); p.write_text(s[:k]+'  use study_clock_mod, only: study_report\n'+s[k:])
p = root/M; s = p.read_text(); k = s.index('  implicit none'); p.write_text(s[:k]+'  use study_clock_mod, only: tick, tock\n'+s[k:])
