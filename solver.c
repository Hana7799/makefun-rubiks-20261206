// Six-view two-phase Rubik's Cube solver core, compiled to WebAssembly.
//
// Algorithm (Kociemba G1 reduction, written from scratch):
//   Phase 1 drives twist, flip and the slice-edge combination into the
//   subgroup G1 = <U,D,R2,F2,L2,B2>; phase 2 solves inside G1. Both phases
//   are depth-first branch-and-bound searches pruned by BFS distance tables
//   generated at startup (slice x twist, slice x flip, twist x flip,
//   corner-perm x slice-perm, UD-edge-perm x slice-perm). A meet-in-the-
//   middle hash table holds every G1 state within MITM_DEPTH moves of solved,
//   so a phase-1 hit can be tested for a short phase-2 finish by a shallow
//   search plus hash lookups instead of a full phase-2 tree.
//
// The host (main.ts) supplies six views of the cube (three choices of U/D
// axis, each for the cube and its inverse) as cubie arrays. Search is
// budgeted by node count only, never by the clock, so output is deterministic.
//
// Corners URF UFL ULB UBR DFR DLF DBL DRB; edges UR UF UL UB DR DF DL DB
// FR FL BL BR. Faces U R F D L B = 0..5; a move is face*3+power with
// power 0/1/2 = quarter/half/three-quarter turn (half-turn metric).

typedef unsigned char u8;
typedef unsigned short u16;
typedef unsigned int u32;
typedef unsigned long long u64;

#ifndef LB_MODE
#define LB_MODE 3
#endif
#define MITM_DEPTH 7
#define MITM_BITS 22
#define MITM_SIZE (1u << MITM_BITS)
#define PHASE2_CAP 100000

static const u8 BASIC_CP[6][8] = {
  {3,0,1,2,4,5,6,7},{4,1,2,0,7,5,6,3},{1,5,2,3,0,4,6,7},
  {0,1,2,3,5,6,7,4},{0,2,6,3,4,1,5,7},{0,1,3,7,4,5,2,6}};
static const u8 BASIC_CO[6][8] = {
  {0,0,0,0,0,0,0,0},{2,0,0,1,1,0,0,2},{1,2,0,0,2,1,0,0},
  {0,0,0,0,0,0,0,0},{0,1,2,0,0,2,1,0},{0,0,1,2,0,0,2,1}};
static const u8 BASIC_EP[6][12] = {
  {3,0,1,2,4,5,6,7,8,9,10,11},{8,1,2,3,11,5,6,7,4,9,10,0},
  {0,9,2,3,4,8,6,7,1,5,10,11},{0,1,2,3,5,6,7,4,8,9,10,11},
  {0,1,10,3,4,5,9,7,8,2,6,11},{0,1,2,11,4,5,6,10,8,9,3,7}};
static const u8 BASIC_EO[6][12] = {
  {0,0,0,0,0,0,0,0,0,0,0,0},{0,0,0,0,0,0,0,0,0,0,0,0},
  {0,1,0,0,0,1,0,0,1,1,0,0},{0,0,0,0,0,0,0,0,0,0,0,0},
  {0,0,0,0,0,0,0,0,0,0,0,0},{0,0,0,1,0,0,0,1,0,0,1,1}};
static const u8 OPPOSITE[6] = {3,4,5,0,1,2};
static const u8 PHASE2_MOVES[10] = {0,1,2,9,10,11,4,7,13,16};
static const int FACT[9] = {1,1,2,6,24,120,720,5040,40320};

typedef struct { u8 cp[8], co[8], ep[12], eo[12]; } Cubie;
static Cubie MOVE_CUBIE[18];

static void identity(Cubie *c) {
  for (int i = 0; i < 8; i++) { c->cp[i] = i; c->co[i] = 0; }
  for (int i = 0; i < 12; i++) { c->ep[i] = i; c->eo[i] = 0; }
}
static void multiply(const Cubie *a, const Cubie *b, Cubie *r) { // a then b
  for (int i = 0; i < 8; i++) { int f = b->cp[i]; r->cp[i] = a->cp[f]; r->co[i] = (a->co[f] + b->co[i]) % 3; }
  for (int i = 0; i < 12; i++) { int f = b->ep[i]; r->ep[i] = a->ep[f]; r->eo[i] = (a->eo[f] + b->eo[i]) & 1; }
}

// -------------------------------------------------------------- coordinates
static int perm_rank(const u8 *p, int n) {
  int rank = 0;
  for (int i = 0; i < n; i++) {
    int smaller = 0;
    for (int j = i + 1; j < n; j++) if (p[j] < p[i]) smaller++;
    rank += smaller * FACT[n - 1 - i];
  }
  return rank;
}
static void perm_unrank(int rank, int n, int offset, u8 *out) {
  u8 avail[8];
  for (int i = 0; i < n; i++) avail[i] = i + offset;
  for (int i = n - 1; i >= 0; i--) {
    int idx = rank / FACT[i]; rank %= FACT[i];
    out[n - 1 - i] = avail[idx];
    for (int j = idx; j < n - 1; j++) avail[j] = avail[j + 1];
  }
}
static int CHOOSE[13][13];
static int twist_of(const Cubie *c) { int v = 0; for (int i = 0; i < 7; i++) v = v * 3 + c->co[i]; return v; }
static int flip_of(const Cubie *c) { int v = 0; for (int i = 0; i < 11; i++) v = v * 2 + c->eo[i]; return v; }
static int slice_of(const Cubie *c) {
  int rank = 0, k = 4;
  for (int i = 11; i >= 0 && k > 0; i--) if (c->ep[i] >= 8) { rank += CHOOSE[i][k]; k--; }
  return rank;
}
static int corner_perm_of(const Cubie *c) { return perm_rank(c->cp, 8); }
static int ud_edge_perm_of(const Cubie *c) { return perm_rank(c->ep, 8); }
static int slice_perm_of(const Cubie *c) {
  u8 p[4]; for (int i = 0; i < 4; i++) p[i] = c->ep[8 + i] - 8;
  return perm_rank(p, 4);
}
static int SLICE_SOLVED;

// --------------------------------------------------------------- move tables
static u16 twist_move[2187 * 18], flip_move[2048 * 18], slice_move[495 * 18];
static u16 corner_move[40320 * 10], ud_edge_move[40320 * 10], slice_perm_move[24 * 10];
static u16 corner_move18[40320 * 18];
static u8 corner_dist[40320];

typedef int (*CoordFn)(const Cubie *);
typedef void (*RepFn)(int, Cubie *);
static void build_move_table(u16 *table, int size, RepFn rep, CoordFn coord,
                             const u8 *moves, int n_moves) {
  for (int v = 0; v < size; v++) {
    Cubie c; rep(v, &c);
    for (int mi = 0; mi < n_moves; mi++) {
      Cubie r; multiply(&c, &MOVE_CUBIE[moves[mi]], &r);
      table[v * n_moves + mi] = coord(&r);
    }
  }
}
static void rep_twist(int v, Cubie *c) {
  identity(c); int sum = 0;
  for (int i = 6; i >= 0; i--) { c->co[i] = v % 3; sum += c->co[i]; v /= 3; }
  c->co[7] = (3 - sum % 3) % 3;
}
static void rep_flip(int v, Cubie *c) {
  identity(c); int sum = 0;
  for (int i = 10; i >= 0; i--) { c->eo[i] = v & 1; sum += c->eo[i]; v >>= 1; }
  c->eo[11] = sum & 1;
}
static void rep_slice(int v, Cubie *c) {
  identity(c);
  int pos[4], np = 0, k = 4;
  for (int i = 11; i >= 0 && k > 0; i--)
    if (v >= CHOOSE[i][k]) { v -= CHOOSE[i][k]; pos[np++] = i; k--; }
  int in_slice[12] = {0};
  for (int i = 0; i < np; i++) in_slice[pos[i]] = 1;
  int s = 8, u = 0;
  for (int i = 0; i < 12; i++) c->ep[i] = in_slice[i] ? s++ : u++;
}
static void rep_corner_perm(int v, Cubie *c) { identity(c); perm_unrank(v, 8, 0, c->cp); }
static void rep_ud_edge_perm(int v, Cubie *c) { identity(c); perm_unrank(v, 8, 0, c->ep); }
static void rep_slice_perm(int v, Cubie *c) { identity(c); perm_unrank(v, 4, 8, c->ep + 8); }

// ------------------------------------------------------------ pruning tables
static u8 prune_slice_twist[495 * 2187];
static u8 prune_slice_flip[495 * 2048];
static u8 prune_twist_flip[2187 * 2048];
static u8 prune_corner_slice[40320 * 24];
static u8 prune_ud_slice[40320 * 24];
static int bfs_queue[2187 * 2048];

static void build_prune(u8 *dist, int size_a, int size_b, const u16 *move_a,
                        const u16 *move_b, int n_moves, int goal_a, int goal_b) {
  int total = size_a * size_b;
  for (int i = 0; i < total; i++) dist[i] = 255;
  int head = 0, tail = 0;
  int goal = goal_a * size_b + goal_b;
  dist[goal] = 0; bfs_queue[tail++] = goal;
  while (head < tail) {
    int cur = bfs_queue[head++];
    int a = cur / size_b, b = cur % size_b;
    int d = dist[cur] + 1;
    const u16 *ma = move_a + a * n_moves;
    const u16 *mb = move_b + b * n_moves;
    for (int mi = 0; mi < n_moves; mi++) {
      int nxt = ma[mi] * size_b + mb[mi];
      if (dist[nxt] == 255) { dist[nxt] = d; bfs_queue[tail++] = nxt; }
    }
  }
}

// ------------------------------------------------- meet-in-the-middle table
// Key: corner(16 bits) | udEdge(16) | slicePerm(5). Value: length in the top
// 4 bits, then phase-2 move indices packed 4 bits each (first move lowest).
static u64 mitm_keys[MITM_SIZE];
static u32 mitm_vals[MITM_SIZE];

static u64 mitm_key(int corner, int ud_edge, int slice_perm) {
  return ((u64)corner << 21) | ((u64)ud_edge << 5) | (u64)slice_perm;
}
static void mitm_insert(u64 key, u32 val) {
  u32 h = (u32)(key * 0x9E3779B97F4A7C15ULL >> (64 - MITM_BITS));
  while (mitm_keys[h] != ~(u64)0) {
    if (mitm_keys[h] == key) return; // BFS order: first insert is shortest
    h = (h + 1) & (MITM_SIZE - 1);
  }
  mitm_keys[h] = key; mitm_vals[h] = val;
}
static int mitm_lookup(u64 key, u32 *val_out) {
  u32 h = (u32)(key * 0x9E3779B97F4A7C15ULL >> (64 - MITM_BITS));
  while (mitm_keys[h] != ~(u64)0) {
    if (mitm_keys[h] == key) { *val_out = mitm_vals[h]; return 1; }
    h = (h + 1) & (MITM_SIZE - 1);
  }
  return 0;
}
// Enumerate phase-2 sequences by increasing length from solved; the inverse
// sequence solves the state reached. We store, for each reached state, the
// solving sequence (reverse + invert each move's power).
static u8 mitm_path[MITM_DEPTH];
static void mitm_dfs(int corner, int ud_edge, int slice_perm, int depth,
                     int max_depth, int prev_face) {
  if (depth == max_depth) {
    u32 val = (u32)depth << 28;
    for (int i = 0; i < depth; i++) {
      int m = mitm_path[depth - 1 - i];           // reverse order
      int inv = (m / 3) * 3 + (2 - m % 3 == 1 ? 1 : (m % 3 == 0 ? 2 : 0));
      int mi = 0;
      while (PHASE2_MOVES[mi] != inv) mi++;
      val |= (u32)mi << (4 * i);
    }
    mitm_insert(mitm_key(corner, ud_edge, slice_perm), val);
    return;
  }
  for (int mi = 0; mi < 10; mi++) {
    int move = PHASE2_MOVES[mi];
    int face = move / 3;
    if (face == prev_face) continue;
    if (prev_face >= 0 && face == OPPOSITE[prev_face] && prev_face > face) continue;
    mitm_path[depth] = move;
    mitm_dfs(corner_move[corner * 10 + mi], ud_edge_move[ud_edge * 10 + mi],
             slice_perm_move[slice_perm * 10 + mi], depth + 1, max_depth, face);
  }
}
static void build_mitm(void) {
  for (u32 i = 0; i < MITM_SIZE; i++) mitm_keys[i] = ~(u64)0;
  for (int d = 0; d <= MITM_DEPTH; d++) mitm_dfs(0, 0, 0, 0, d, -1);
}

// --------------------------------------------------------------------- init
__attribute__((export_name("init")))
void init(void) {
  for (int n = 0; n <= 12; n++)
    for (int k = 0; k <= 12; k++)
      CHOOSE[n][k] = (k < 0 || k > n) ? 0 : (k == 0 || k == n ? 1 : CHOOSE[n-1][k-1] + CHOOSE[n-1][k]);
  for (int face = 0; face < 6; face++) {
    Cubie basic, cur;
    for (int i = 0; i < 8; i++) { basic.cp[i] = BASIC_CP[face][i]; basic.co[i] = BASIC_CO[face][i]; }
    for (int i = 0; i < 12; i++) { basic.ep[i] = BASIC_EP[face][i]; basic.eo[i] = BASIC_EO[face][i]; }
    identity(&cur);
    for (int p = 0; p < 3; p++) {
      Cubie nxt; multiply(&cur, &basic, &nxt); cur = nxt;
      MOVE_CUBIE[face * 3 + p] = cur;
    }
  }
  Cubie id; identity(&id); SLICE_SOLVED = slice_of(&id);
  u8 all_moves[18];
  for (int i = 0; i < 18; i++) all_moves[i] = i;
  build_move_table(twist_move, 2187, rep_twist, twist_of, all_moves, 18);
  build_move_table(flip_move, 2048, rep_flip, flip_of, all_moves, 18);
  build_move_table(slice_move, 495, rep_slice, slice_of, all_moves, 18);
  build_move_table(corner_move, 40320, rep_corner_perm, corner_perm_of, PHASE2_MOVES, 10);
  build_move_table(ud_edge_move, 40320, rep_ud_edge_perm, ud_edge_perm_of, PHASE2_MOVES, 10);
  build_move_table(slice_perm_move, 24, rep_slice_perm, slice_perm_of, PHASE2_MOVES, 10);
  build_prune(prune_slice_twist, 495, 2187, slice_move, twist_move, 18, SLICE_SOLVED, 0);
  build_prune(prune_slice_flip, 495, 2048, slice_move, flip_move, 18, SLICE_SOLVED, 0);
  build_prune(prune_twist_flip, 2187, 2048, twist_move, flip_move, 18, 0, 0);
  build_prune(prune_corner_slice, 40320, 24, corner_move, slice_perm_move, 10, 0, 0);
  build_prune(prune_ud_slice, 40320, 24, ud_edge_move, slice_perm_move, 10, 0, 0);
  build_move_table(corner_move18, 40320, rep_corner_perm, corner_perm_of, all_moves, 18);
  for (int i = 0; i < 40320; i++) corner_dist[i] = 255;
  {
    int head = 0, tail = 0;
    corner_dist[0] = 0; bfs_queue[tail++] = 0;
    while (head < tail) {
      int cur = bfs_queue[head++];
      int d = corner_dist[cur] + 1;
      for (int mi = 0; mi < 18; mi++) {
        int nxt = corner_move18[cur * 18 + mi];
        if (corner_dist[nxt] == 255) { corner_dist[nxt] = d; bfs_queue[tail++] = nxt; }
      }
    }
  }
  build_mitm();
}

// ------------------------------------------------------------------- search
static long long nodes, budget, level_deadline, phase2_deadline;
static int aborted, level_aborted, phase2_aborted;
static int best, best_view, cur_view, sol_found, early_exit;
static u8 best_moves[32];
static Cubie view_cubie;
static u8 path1[24], path2[24];
static int path2_len;
static long long stat_hits, stat_p2;

static void record_solution(int depth1) {
  // path1[0..depth1) + path2[0..path2_len), simplified by merging adjacent
  // same-face moves (can occur at the phase boundary / MITM seam).
  u8 seq[40]; int n = 0;
  for (int i = 0; i < depth1; i++) seq[n++] = path1[i];
  for (int i = 0; i < path2_len; i++) seq[n++] = path2[i];
  int changed = 1;
  while (changed) {
    changed = 0;
    for (int i = 0; i + 1 < n; i++) {
      if (seq[i] / 3 == seq[i + 1] / 3) {
        int power = (seq[i] % 3 + 1) + (seq[i + 1] % 3 + 1);
        if (power % 4 == 0) {
          for (int j = i; j + 2 < n; j++) seq[j] = seq[j + 2];
          n -= 2;
        } else {
          seq[i] = (seq[i] / 3) * 3 + (power % 4 - 1);
          for (int j = i + 1; j + 1 < n; j++) seq[j] = seq[j + 1];
          n -= 1;
        }
        changed = 1;
        break;
      }
    }
  }
  if (n < best || !sol_found) {
    if (n < best) best = n;
    sol_found = 1;
    best_view = cur_view;
    for (int i = 0; i < n; i++) best_moves[i] = seq[i];
  }
}

// Phase 2 as shallow DFS + MITM lookup: find any finish with
// depth1 + path2_len + tail < best.
static void phase2(int corner, int ud_edge, int slice_perm, int remaining,
                   int prev_face, int depth1) {
  if (aborted || phase2_aborted || (early_exit && sol_found && best <= 20)) return;
  stat_p2++;
  if (++nodes > budget) { aborted = 1; return; }
  if (nodes > phase2_deadline) { phase2_aborted = 1; return; }
  u32 val;
  if (mitm_lookup(mitm_key(corner, ud_edge, slice_perm), &val)) {
    int tail = val >> 28;
    if (depth1 + path2_len + tail <= best) { // record_solution merges same-face seams
      int save = path2_len;
      for (int i = 0; i < tail; i++) path2[path2_len++] = PHASE2_MOVES[(val >> (4 * i)) & 15];
      record_solution(depth1);
      path2_len = save;
    }
    return; // shortest tail for this state; deeper DFS cannot beat it
  }
  if (remaining <= MITM_DEPTH) return; // no tail within reach
  int lb = prune_corner_slice[corner * 24 + slice_perm];
  int lb2 = prune_ud_slice[ud_edge * 24 + slice_perm];
  if (lb2 > lb) lb = lb2;
  if (lb > remaining) return;
  // Candidate moves ordered by child lower bound, static buffer per depth.
  static int cand[24][10][5];
  int *buf = cand[path2_len][0];
  int nc = 0;
  for (int mi = 0; mi < 10; mi++) {
    int move = PHASE2_MOVES[mi];
    int face = move / 3;
    if (face == prev_face) continue;
    if (prev_face >= 0 && face == OPPOSITE[prev_face] && prev_face > face) continue;
    int c2 = corner_move[corner * 10 + mi];
    int u2 = ud_edge_move[ud_edge * 10 + mi];
    int s2 = slice_perm_move[slice_perm * 10 + mi];
    int clb = prune_corner_slice[c2 * 24 + s2];
    int clb2 = prune_ud_slice[u2 * 24 + s2];
    if (clb2 > clb) clb = clb2;
    if (clb <= remaining - 1) {
      buf[nc * 5 + 0] = clb; buf[nc * 5 + 1] = mi;
      buf[nc * 5 + 2] = c2; buf[nc * 5 + 3] = u2; buf[nc * 5 + 4] = s2;
      nc++;
    }
  }
  for (int i = 1; i < nc; i++) {
    int tmp[5];
    for (int k = 0; k < 5; k++) tmp[k] = buf[i * 5 + k];
    int j = i - 1;
    while (j >= 0 && buf[j * 5] > tmp[0]) {
      for (int k = 0; k < 5; k++) buf[(j + 1) * 5 + k] = buf[j * 5 + k];
      j--;
    }
    for (int k = 0; k < 5; k++) buf[(j + 1) * 5 + k] = tmp[k];
  }
  for (int i = 0; i < nc; i++) {
    int mi = buf[i * 5 + 1];
    path2[path2_len++] = PHASE2_MOVES[mi];
    phase2(buf[i * 5 + 2], buf[i * 5 + 3], buf[i * 5 + 4], remaining - 1,
           PHASE2_MOVES[mi] / 3, depth1);
    path2_len--;
    if (aborted || phase2_aborted) return;
    if (depth1 + path2_len + 1 >= best) return;
  }
}

static void enter_phase2(int depth1, int corner) {
  u8 ep[12];
  for (int i = 0; i < 12; i++) ep[i] = view_cubie.ep[i];
  for (int i = 0; i < depth1; i++) {
    const u8 *mp = MOVE_CUBIE[path1[i]].ep;
    u8 nxt[12];
    for (int j = 0; j < 12; j++) nxt[j] = ep[mp[j]];
    for (int j = 0; j < 12; j++) ep[j] = nxt[j];
  }
  int ud_edge = perm_rank(ep, 8);
  u8 sp[4]; for (int i = 0; i < 4; i++) sp[i] = ep[8 + i] - 8;
  int slice_perm = perm_rank(sp, 4);
  int lb = prune_corner_slice[corner * 24 + slice_perm];
  int lb2 = prune_ud_slice[ud_edge * 24 + slice_perm];
  if (lb2 > lb) lb = lb2;
  if (depth1 + lb > best) return;
  path2_len = 0;
  phase2_aborted = 0;
  phase2_deadline = nodes + PHASE2_CAP;
  if (phase2_deadline > budget) phase2_deadline = budget;
  // prev_face -1: a phase-2 first move on the same face as the last phase-1
  // move can merge with it and shorten the total; record_solution merges.
  phase2(corner, ud_edge, slice_perm, best - depth1, -1, depth1);
}

static int slice_buf[24][18];
static int corner_buf[24][18];
static void phase1(int twist, int flip, int slice, int corner, int remaining,
                   int prev_face, int depth1, int depth) {
  if (aborted || level_aborted || (early_exit && sol_found && best <= 20)) return;
  if (++nodes > budget) { aborted = 1; return; }
  if (nodes > level_deadline) { level_aborted = 1; return; }
  if (remaining == 0) {
    if (twist == 0 && flip == 0 && slice == SLICE_SOLVED) {
      stat_hits++;
      enter_phase2(depth1, corner);
    }
    return;
  }
  const u16 *tm = twist_move + twist * 18;
  const u16 *fm = flip_move + flip * 18;
  const u16 *sm = slice_move + slice * 18;
  // Children bucketed by lower bound (counting sort; lb <= remaining-1 <= 17),
  // most promising first. Static buffers per depth avoid allocation.
  static int cand[24][18][4];
  int *buf = cand[depth][0];
  int nc = 0;
  for (int move = 0; move < 18; move++) {
    int face = move / 3;
    if (face == prev_face) continue;
    if (prev_face >= 0 && face == OPPOSITE[prev_face] && prev_face > face) continue;
    int t2 = tm[move], f2 = fm[move], s2 = sm[move];
    int lb = prune_slice_twist[s2 * 2187 + t2];
#if LB_MODE >= 2
    int lb2 = prune_slice_flip[s2 * 2048 + f2];
    if (lb2 > lb) lb = lb2;
#endif
#if LB_MODE >= 3
    int lb3 = prune_twist_flip[t2 * 2048 + f2];
    if (lb3 > lb) lb = lb3;
#endif
    if (lb <= remaining - 1) {
      int c2 = corner_move18[corner * 18 + move];
      // Total-length bound: any completion through this child needs at
      // least corner_dist[c2] further moves to home the corners.
      if (depth + 1 + corner_dist[c2] >= best) continue;
      buf[nc * 4 + 0] = lb; buf[nc * 4 + 1] = move;
      buf[nc * 4 + 2] = t2; buf[nc * 4 + 3] = f2;
      slice_buf[depth][nc] = s2;
      corner_buf[depth][nc] = c2;
      nc++;
    }
  }
  for (int want = 0; want <= remaining - 1; want++) {
    for (int i = 0; i < nc; i++) {
      if (buf[i * 4] != want) continue;
      int move = buf[i * 4 + 1];
      path1[depth] = move;
      phase1(buf[i * 4 + 2], buf[i * 4 + 3], slice_buf[depth][i],
             corner_buf[depth][i], remaining - 1, move / 3, depth1, depth + 1);
      if (aborted || level_aborted) return;
    }
  }
}

static u8 input_buf[6 * 40];
// ------------------------------------------------------------ host interface
// Input buffer: 6 views x 40 bytes (cp[8] co[8] ep[12] eo[12]).
__attribute__((export_name("input_ptr"))) u8 *input_ptr(void) { return input_buf; }
__attribute__((export_name("get_best_len"))) int get_best_len(void) { return best; }
__attribute__((export_name("get_best_view"))) int get_best_view(void) { return best_view; }
__attribute__((export_name("get_move"))) int get_move(int i) { return best_moves[i]; }
__attribute__((export_name("get_nodes"))) int get_nodes(void) { return (int)nodes; }
__attribute__((export_name("get_hits"))) int get_hits(void) { return (int)stat_hits; }
__attribute__((export_name("get_p2"))) int get_p2(void) { return (int)stat_p2; }

// Solve with a total node budget across the six views. Returns best length.
static int init_best = 0;
__attribute__((export_name("set_init_best"))) void set_init_best(int b) { init_best = b; }
__attribute__((export_name("solve")))
int solve(int node_budget) {
  budget = node_budget;
  nodes = 0; aborted = 0; best = init_best ? init_best : 19; early_exit = init_best >= 21; sol_found = 0; init_best = 0; best_view = -1;
  stat_hits = 0; stat_p2 = 0;

  // Per-view phase-1 lower bounds, views searched in increasing lb order.
  int order[6], lb1[6];
  Cubie cubies[6];
  for (int v = 0; v < 6; v++) {
    u8 *p = input_buf + v * 40;
    for (int i = 0; i < 8; i++) { cubies[v].cp[i] = p[i]; cubies[v].co[i] = p[8 + i]; }
    for (int i = 0; i < 12; i++) { cubies[v].ep[i] = p[16 + i]; cubies[v].eo[i] = p[28 + i]; }
    int tw = twist_of(&cubies[v]), fl = flip_of(&cubies[v]), sl = slice_of(&cubies[v]);
    int lb = prune_slice_twist[sl * 2187 + tw];
    int lb2 = prune_slice_flip[sl * 2048 + fl];
    if (lb2 > lb) lb = lb2;
    int lb3 = prune_twist_flip[tw * 2048 + fl];
    if (lb3 > lb) lb = lb3;
    lb1[v] = lb; order[v] = v;
  }
  for (int i = 1; i < 6; i++) {
    int o = order[i], j = i - 1;
    while (j >= 0 && lb1[order[j]] > lb1[o]) { order[j + 1] = order[j]; j--; }
    order[j + 1] = o;
  }

  // Single pass: views in lb order, phase-1 depths increasing, each level
  // capped by a weighted share of the remaining budget (unused share rolls
  // forward). Weights peak at the depths where short totals usually split.
    static const int W[9] = {1, 1, 2, 4, 8, 16, 24, 0, 0};
  for (int oi = 0; oi < 6 && !aborted && best > 14; oi++) {
    int v = order[oi];
    view_cubie = cubies[v];
    int tw = twist_of(&cubies[v]), fl = flip_of(&cubies[v]), sl = slice_of(&cubies[v]);
    long long view_cap = (budget - nodes) / (6 - oi);
    long long view_deadline = nodes + view_cap;
    int wsum = 0;
    for (int k = 0; k < 9; k++) wsum += W[k];
    for (int k = 0; k < 9 && !aborted && best > 14; k++) {
      int d1 = lb1[v] + k;
      if (d1 >= best || wsum == 0) break;
      if (W[k] == 0) continue;
      long long cap = (view_deadline - nodes) * W[k] / wsum;
      wsum -= W[k];
      cur_view = v;
      level_aborted = 0;
      #ifdef NOCAP
      level_deadline = budget;
#else
      level_deadline = nodes + cap;
#endif
      if (level_deadline > budget) level_deadline = budget;
      phase1(tw, fl, sl, corner_perm_of(&cubies[v]), d1, -1, d1, 0);
    }
  }
  return best;
}
