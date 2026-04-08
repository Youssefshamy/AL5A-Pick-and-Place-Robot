#include <Servo.h>
#include <BasicLinearAlgebra.h>
using namespace BLA;

// ======================= PINS =======================
#define PIN_BASE 2
#define PIN_SHLDR 3
#define PIN_ELB 4
#define PIN_WRIST 10
#define PIN_GRIP 11

Servo baseS, shldrS, elbS, wristS, gripS;

// ======================= ROBOT GEOMETRY =======================
// cm
const float L1 = 9.53f;      // shoulder -> elbow
const float L2 = 10.80f;     // elbow -> wrist/tip model
const float BASE_H = 6.50f;  // shoulder height above table

// ======================= SERVO CALIBRATION =======================
const int BASE_ZERO = 90;
const int SHOULDER_ZERO = 90;
const int ELBOW_ZERO = 90;
const int WRIST_ZERO = 90;

const int BASE_SIGN = +1;
const int SHOULDER_SIGN = -1;
const int ELBOW_SIGN = +1;
const int WRIST_SIGN = +1;

// ======================= GRIPPER =======================
const int GRIP_OPEN = 45;
const int GRIP_CLOSE = 135;

// ======================= POSES =======================
struct Pose {
  float x, y, z;
};

struct Node {
  Pose p;
  int parent;
};

// Coordinates
Pose initP  = {12.0f,  0.0f, 6.0f};
Pose pickP  = {15.5f,  8.0f, 7.0f};
Pose placeP = {14.5f, -8.0f, 2.0f};


const float APPROACH_H = 4.0f;

// ======================= PLANNER SETTINGS =======================
const int   INTERP_STEPS = 20;
const int   STEP_DELAY_MS = 35;

const int   MAX_RRT_NODES = 120;
const int   MAX_PATH_PTS = 40;
const float RRT_STEP = 2.0f;
const float GOAL_BIAS = 0.30f;

const float TABLE_Z_MIN = 2.0f;
const float TABLE_Z_MAX = 15.0f;
const float XY_MAX = 18.0f;

// ======================= IK SETTINGS =======================
const int   IK_MAX_ITERS = 60;
const float IK_TOL = 0.45f;   // cm
const float IK_EPS = 0.015f;
const float IK_DAMP = 0.18f;

// ======================= STATE =======================
BLA::Matrix<3> currentQ = {0.0f, 0.35f, -0.70f};   // [base, shoulder, elbow] radians
Pose currentP = {12.0f, 0.0f, 8.0f};

// ======================= HELPERS =======================
float clampf(float v, float lo, float hi) {
  if (v < lo) return lo;
  if (v > hi) return hi;
  return v;
}

int clampi(int v, int lo, int hi) {
  if (v < lo) return lo;
  if (v > hi) return hi;
  return v;
}

float dist3(Pose a, Pose b) {
  float dx = a.x - b.x;
  float dy = a.y - b.y;
  float dz = a.z - b.z;
  return sqrt(dx * dx + dy * dy + dz * dz);
}

Pose lerpPose(Pose a, Pose b, float t) {
  Pose p;
  p.x = a.x + t * (b.x - a.x);
  p.y = a.y + t * (b.y - a.y);
  p.z = a.z + t * (b.z - a.z);
  return p;
}

float vecNorm3(const BLA::Matrix<3>& v) {
  return sqrt(v(0) * v(0) + v(1) * v(1) + v(2) * v(2));
}

int toServoDeg(float rad, int zeroDeg, int signDir) {
  int deg = (int)round(zeroDeg + signDir * (rad * 180.0f / PI));
  return clampi(deg, 0, 180);
}

// ======================= FORWARD KINEMATICS WITH BLA =======================
BLA::Matrix<4,4> RotZ(float a) {
  float c = cos(a), s = sin(a);
  BLA::Matrix<4,4> R = {
     c, -s, 0, 0,
     s,  c, 0, 0,
     0,  0, 1, 0,
     0,  0, 0, 1
  };
  return R;
}

BLA::Matrix<4,4> RotY(float a) {
  float c = cos(a), s = sin(a);
  BLA::Matrix<4,4> R = {
     c, 0, -s, 0,
     0, 1,  0, 0,
     s, 0,  c, 0,
     0, 0,  0, 1
  };
  return R;
}

BLA::Matrix<4,4> TransX(float d) {
  BLA::Matrix<4,4> T = {
     1,0,0,d,
     0,1,0,0,
     0,0,1,0,
     0,0,0,1
  };
  return T;
}

BLA::Matrix<4,4> TransZ(float d) {
  BLA::Matrix<4,4> T = {
     1,0,0,0,
     0,1,0,0,
     0,0,1,d,
     0,0,0,1
  };
  return T;
}

BLA::Matrix<3> fkPosition(const BLA::Matrix<3>& q) {
  BLA::Matrix<4,4> T =
      RotZ(q(0)) *
      TransZ(BASE_H) *
      RotY(q(1)) *
      TransX(L1) *
      RotY(q(2)) *
      TransX(L2);

  BLA::Matrix<4> tip = {0, 0, 0, 1};
  BLA::Matrix<4> p4 = T * tip;

  BLA::Matrix<3> p = {p4(0), p4(1), p4(2)};
  return p;
}

Pose fkPose(const BLA::Matrix<3>& q) {
  BLA::Matrix<3> p = fkPosition(q);
  Pose out;
  out.x = p(0);
  out.y = p(1);
  out.z = p(2);
  return out;
}

// ======================= ANALYTICAL IK SEED =======================
// Used only to get a good starting guess for Jacobian IK
bool analyticIKSeed(const Pose& target, BLA::Matrix<3>& qSeed) {
  float r = sqrt(target.x * target.x + target.y * target.y);
  float z = target.z - BASE_H;

  float c2 = (r * r + z * z - L1 * L1 - L2 * L2) / (2.0f * L1 * L2);
  if (c2 < -1.0f || c2 > 1.0f) return false;

  float q0 = atan2(target.y, target.x);

  // choose elbow-down branch
  float q2 = -acos(c2);
  float k1 = L1 + L2 * cos(q2);
  float k2 = L2 * sin(q2);
  float q1 = atan2(z, r) - atan2(k2, k1);

  qSeed(0) = q0;
  qSeed(1) = q1;
  qSeed(2) = q2;

  return true;
}

// ======================= JACOBIAN IK =======================
bool solveIKJacobian(const Pose& target, BLA::Matrix<3>& q) {
  BLA::Matrix<3> targetV = {target.x, target.y, target.z};

  for (int iter = 0; iter < IK_MAX_ITERS; iter++) {
    BLA::Matrix<3> p = fkPosition(q);
    BLA::Matrix<3> err = targetV - p;

    if (vecNorm3(err) < IK_TOL) return true;

    BLA::Matrix<3,3> J;

    for (int i = 0; i < 3; i++) {
      BLA::Matrix<3> q2 = q;
      q2(i) += IK_EPS;
      BLA::Matrix<3> p2 = fkPosition(q2);

      J(0, i) = (p2(0) - p(0)) / IK_EPS;
      J(1, i) = (p2(1) - p(1)) / IK_EPS;
      J(2, i) = (p2(2) - p(2)) / IK_EPS;
    }

    BLA::Matrix<3,3> I = {
      1,0,0,
      0,1,0,
      0,0,1
    };

    BLA::Matrix<3,3> A = J * ~J + (IK_DAMP * IK_DAMP) * I;
    BLA::Matrix<3> dq = ~J * Inverse(A) * err;

    q += dq;

    // joint limits
    q(0) = clampf(q(0), -PI / 2.0f,  PI / 2.0f);
    q(1) = clampf(q(1), -1.20f, 1.20f);
    q(2) = clampf(q(2), -1.60f, 0.20f);
  }

  return false;
}

// ======================= ROBUST IK WRAPPER =======================
bool solveIKRobust(const Pose& target, BLA::Matrix<3>& qOut) {
  // 1) try analytical seed
  BLA::Matrix<3> qSeed;
  if (analyticIKSeed(target, qSeed)) {
    BLA::Matrix<3> qTry = qSeed;
    if (solveIKJacobian(target, qTry)) {
      qOut = qTry;
      return true;
    }
  }

  // 2) try from currentQ
  {
    BLA::Matrix<3> qTry = currentQ;
    if (solveIKJacobian(target, qTry)) {
      qOut = qTry;
      return true;
    }
  }

  // 3) try a few fallback seeds
  BLA::Matrix<3> seeds[5] = {
    {0.0f,  0.2f, -0.5f},
    {0.0f,  0.5f, -0.8f},
    {0.2f,  0.4f, -0.7f},
    {-0.2f, 0.4f, -0.7f},
    {0.0f,  0.0f, -0.3f}
  };

  for (int i = 0; i < 5; i++) {
    BLA::Matrix<3> qTry = seeds[i];
    if (solveIKJacobian(target, qTry)) {
      qOut = qTry;
      return true;
    }
  }

  return false;
}

// ======================= WRITE SERVOS =======================
void writeRobot(const BLA::Matrix<3>& q, int gripCmd) {
  float wristRad = -(q(1) + q(2));

  baseS.write(toServoDeg(q(0), BASE_ZERO, BASE_SIGN));
  shldrS.write(toServoDeg(q(1), SHOULDER_ZERO, SHOULDER_SIGN));
  elbS.write(toServoDeg(q(2), ELBOW_ZERO, ELBOW_SIGN));
  wristS.write(toServoDeg(wristRad, WRIST_ZERO, WRIST_SIGN));
  gripS.write(gripCmd);
}

void goSafeStartupPose() {
  baseS.write(90);
  shldrS.write(90);
  elbS.write(90);
  wristS.write(90);
  gripS.write(GRIP_OPEN);
  delay(1200);
}

// ======================= VALIDITY CHECKS =======================
bool poseValid(const Pose& p) {
  float r = sqrt(p.x * p.x + p.y * p.y);
  if (r > XY_MAX) return false;
  if (p.z < TABLE_Z_MIN) return false;
  if (p.z > TABLE_Z_MAX) return false;
  return true;
}

bool edgeValid(const Pose& a, const Pose& b) {
  const int samples = 12;
  for (int i = 0; i <= samples; i++) {
    float t = (float)i / samples;
    Pose p = lerpPose(a, b, t);
    if (!poseValid(p)) return false;
  }
  return true;
}

// ======================= RRT HELPERS =======================
Pose randomPose() {
  Pose p;
  p.x = random(700, 1500) / 100.0f;  // 7.0 to 15.0
  p.y = random(-700, 700) / 100.0f;  // -7.0 to 7.0
  p.z = random(300, 1200) / 100.0f;  // 3.0 to 12.0
  return p;
}

Pose steerToward(const Pose& from, const Pose& to, float step) {
  float d = dist3(from, to);
  if (d <= step) return to;
  float t = step / d;
  return lerpPose(from, to, t);
}

int nearestNode(Node nodes[], int count, const Pose& p) {
  int bestIdx = 0;
  float bestD = dist3(nodes[0].p, p);

  for (int i = 1; i < count; i++) {
    float d = dist3(nodes[i].p, p);
    if (d < bestD) {
      bestD = d;
      bestIdx = i;
    }
  }
  return bestIdx;
}

// ======================= RRT PLANNER =======================
bool planRRT(const Pose& start, const Pose& goal, Pose outPath[], int& outCount) {
  outCount = 0;

  if (edgeValid(start, goal)) {
    outPath[0] = goal;
    outCount = 1;
    return true;
  }

  Node nodes[MAX_RRT_NODES];
  int nodeCount = 1;
  nodes[0].p = start;
  nodes[0].parent = -1;

  for (int iter = 0; iter < MAX_RRT_NODES - 2; iter++) {
    Pose sample;
    if (random(0, 1000) < (int)(GOAL_BIAS * 1000.0f)) {
      sample = goal;
    } else {
      sample = randomPose();
    }

    if (!poseValid(sample)) continue;

    int nearIdx = nearestNode(nodes, nodeCount, sample);
    Pose newP = steerToward(nodes[nearIdx].p, sample, RRT_STEP);

    if (!poseValid(newP)) continue;
    if (!edgeValid(nodes[nearIdx].p, newP)) continue;

    nodes[nodeCount].p = newP;
    nodes[nodeCount].parent = nearIdx;
    nodeCount++;

    if (dist3(newP, goal) < RRT_STEP && edgeValid(newP, goal)) {
      nodes[nodeCount].p = goal;
      nodes[nodeCount].parent = nodeCount - 1;

      Pose rev[MAX_PATH_PTS];
      int revCount = 0;
      int idx = nodeCount;

      while (idx >= 0 && revCount < MAX_PATH_PTS) {
        rev[revCount++] = nodes[idx].p;
        idx = nodes[idx].parent;
      }

      outCount = 0;
      for (int i = revCount - 2; i >= 0; i--) {
        outPath[outCount++] = rev[i];
      }

      return true;
    }
  }

  return false;
}

// ======================= MOTION EXECUTION =======================
bool moveSegment(const Pose& target, int gripCmd, bool useRRT) {
  if (!poseValid(target)) {
    Serial.println("Target invalid.");
    return false;
  }

  Pose path[MAX_PATH_PTS];
  int pathCount = 0;

  if (useRRT) {
    if (!planRRT(currentP, target, path, pathCount)) {
      Serial.println("Planner failed.");
      return false;
    }
  } else {
    path[0] = target;
    pathCount = 1;
  }

  Pose segStart = currentP;

  for (int i = 0; i < pathCount; i++) {
    Pose segGoal = path[i];

    for (int s = 1; s <= INTERP_STEPS; s++) {
      float t = (float)s / INTERP_STEPS;
      Pose p = lerpPose(segStart, segGoal, t);

      BLA::Matrix<3> qNext;
      if (!solveIKRobust(p, qNext)) {
        Serial.println("IK failed.");
        return false;
      }

      currentQ = qNext;
      writeRobot(currentQ, gripCmd);
      delay(STEP_DELAY_MS);
    }

    segStart = segGoal;
  }

  currentP = target;
  return true;
}

// ======================= TASK SEQUENCE =======================
void runPickPlace() {
  Pose pickAbove  = {pickP.x,  pickP.y,  pickP.z  + APPROACH_H};
  Pose placeAbove = {placeP.x, placeP.y, placeP.z + APPROACH_H};

  if (!moveSegment(initP, GRIP_OPEN, true)) return;
  delay(300);

  if (!moveSegment(pickAbove, GRIP_OPEN, true)) return;
  if (!moveSegment(pickP, GRIP_OPEN, false)) return;
  delay(300);

  gripS.write(GRIP_CLOSE);
  delay(600);

  if (!moveSegment(pickAbove, GRIP_CLOSE, false)) return;
  if (!moveSegment(initP, GRIP_CLOSE, true)) return;
  delay(300);

  if (!moveSegment(placeAbove, GRIP_CLOSE, true)) return;
  if (!moveSegment(placeP, GRIP_CLOSE, false)) return;
  delay(300);

  gripS.write(GRIP_OPEN);
  delay(600);

  if (!moveSegment(placeAbove, GRIP_OPEN, false)) return;
  if (!moveSegment(initP, GRIP_OPEN, true)) return;

  Serial.println("Done.");
}

// ======================= SETUP =======================
void setup() {
  Serial.begin(9600);
  randomSeed(analogRead(A0));

  baseS.attach(PIN_BASE);
  shldrS.attach(PIN_SHLDR);
  elbS.attach(PIN_ELB);
  wristS.attach(PIN_WRIST);
  gripS.attach(PIN_GRIP);

  delay(800);
  goSafeStartupPose();

  if (solveIKRobust(initP, currentQ)) {
    writeRobot(currentQ, GRIP_OPEN);
    currentP = initP;

    Pose check = fkPose(currentQ);
    Serial.println("AL5A ready.");
    Serial.print("FK init = ");
    Serial.print(check.x); Serial.print(", ");
    Serial.print(check.y); Serial.print(", ");
    Serial.println(check.z);
    Serial.println("Send g to start.");
  } else {
    Serial.println("Startup IK failed.");
    Serial.println("Try flipping SHOULDER_SIGN or ELBOW_SIGN.");
  }
}

// ======================= LOOP =======================
void loop() {
  if (Serial.available()) {
    char c = Serial.read();
    if (c == 'g' || c == 'G') {
      runPickPlace();
    }
  }
}