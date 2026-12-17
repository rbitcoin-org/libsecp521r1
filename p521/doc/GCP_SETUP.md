# Ephemeral GCP Spot Runner Setup for `rbitcoin-org/libsecp521r1`

This repository's `.github/workflows/ci.yml` runs the full Linux x86_64 and ARM64
CI matrix (including Valgrind `ctime_tests`, MSan, ASan/UBSan, QEMU cross-arch,
and CMake/Autotools builds) on ephemeral GCP Spot VMs orchestrated by
`p521/ci/gcp_ci.py` and `p521/ci/gcp_worker.py` (with macOS and Windows running on
GitHub-hosted runners).

`p521-bench.yml` (cross-platform P-521 tests + `secp521r1` vs `secp256k1` benchmarks)
runs exclusively on GitHub-hosted runners and requires **no GCP configuration**.

---

## 1. Option A: Reuse Your Existing `libbkcurves-ci` GCP Project (Recommended)

If you already have `libbkcurves-ci` configured with a $40/month budget and raised
vCPU quota, you can grant `rbitcoin-org/libsecp521r1` access to the **same** GCP
project and WIF pool (or create a dedicated service account inside it) so both
repos share the same credits and quota:

```bash
export PROJECT_ID="libbkcurves-ci"
export REPO="rbitcoin-org/libsecp521r1"
export PROJECT_NUM="$(gcloud projects describe "$PROJECT_ID" --format='value(projectNumber)')"
export SA_NAME="libsecp521r1-ci"
export SA_EMAIL="${SA_NAME}@${PROJECT_ID}.iam.gserviceaccount.com"

# Create a dedicated service account (least privilege)
gcloud iam service-accounts create "$SA_NAME" \
  --project="$PROJECT_ID" \
  --display-name="GitHub Actions CI for libsecp521r1"

# Grant compute instance admin + SA user on self (needed to boot Spot VMs)
gcloud projects add-iam-policy-binding "$PROJECT_ID" \
  --member="serviceAccount:${SA_EMAIL}" \
  --role="roles/compute.instanceAdmin.v1"

gcloud iam service-accounts add-iam-policy-binding "$SA_EMAIL" \
  --project="$PROJECT_ID" \
  --member="serviceAccount:${SA_EMAIL}" \
  --role="roles/iam.serviceAccountUser"

# Bind ONLY trusted non-fork runs from rbitcoin-org/libsecp521r1 in your WIF pool
# (assuming existing pool "github" and provider "github-oidc")
gcloud iam service-accounts add-iam-policy-binding "$SA_EMAIL" \
  --project="$PROJECT_ID" \
  --role="roles/iam.workloadIdentityUser" \
  --member="principalSet://iam.googleapis.com/projects/${PROJECT_NUM}/locations/global/workloadIdentityPools/github/attribute.repository/${REPO}"
```

> **Security (Fork PR Protection):** Ensure the OIDC provider's `--attribute-condition`
> rejects pull requests from forks (or restricts to `rbitcoin-org/libsecp521r1` and
> `rbitcoin-org/libbkcurves` non-fork events), e.g.:
> ```
> assertion.repository_owner == 'rbitcoin-org' &&
> (assertion.event_name != 'pull_request' || assertion.ref != '')
> ```
> AND enable GitHub **Settings -> Actions -> General -> Fork pull request workflows
> -> Require approval for all outside collaborators**.

---

## 2. Option B: Dedicated GCP Project (`libsecp521r1-ci`) + $40/mo Budget

```bash
export PROJECT_ID="libsecp521r1-ci"
export BILLING_ACCOUNT="<YOUR_BILLING_ACCOUNT_ID>"   # gcloud billing accounts list
export REPO="rbitcoin-org/libsecp521r1"

gcloud projects create "$PROJECT_ID" --name="libsecp521r1 CI"
gcloud billing projects link "$PROJECT_ID" --billing-account="$BILLING_ACCOUNT"
gcloud services enable compute.googleapis.com iam.googleapis.com \
  iamcredentials.googleapis.com billingbudgets.googleapis.com --project="$PROJECT_ID"

# Create $40/month budget alert (50%, 80%, 100%)
gcloud billing budgets create \
  --billing-account="$BILLING_ACCOUNT" \
  --display-name="libsecp521r1-ci 40 USD/mo cap" \
  --budget-amount=40USD \
  --filter-projects="projects/${PROJECT_ID}" \
  --threshold-rule=percent=0.5 \
  --threshold-rule=percent=0.8 \
  --threshold-rule=percent=1.0

# Create Workload Identity Pool & OIDC Provider
gcloud iam workload-identity-pools create github \
  --project="$PROJECT_ID" --location=global --display-name="GitHub Actions"

gcloud iam workload-identity-pools providers create-oidc github-oidc \
  --project="$PROJECT_ID" --location=global --workload-identity-pool=github \
  --issuer-uri="https://token.actions.githubusercontent.com" \
  --attribute-mapping="google.subject=assertion.sub,attribute.repository=assertion.repository,attribute.repository_owner=assertion.repository_owner,attribute.event_name=assertion.event_name" \
  --attribute-condition="assertion.repository == 'rbitcoin-org/libsecp521r1'"

# Create Service Account and bind WIF
export PROJECT_NUM="$(gcloud projects describe "$PROJECT_ID" --format='value(projectNumber)')"
export SA_EMAIL="libsecp521r1-ci@${PROJECT_ID}.iam.gserviceaccount.com"
gcloud iam service-accounts create libsecp521r1-ci --project="$PROJECT_ID"
gcloud projects add-iam-policy-binding "$PROJECT_ID" \
  --member="serviceAccount:${SA_EMAIL}" --role="roles/compute.instanceAdmin.v1"
gcloud iam service-accounts add-iam-policy-binding "$SA_EMAIL" \
  --project="$PROJECT_ID" --member="serviceAccount:${SA_EMAIL}" --role="roles/iam.serviceAccountUser"
gcloud iam service-accounts add-iam-policy-binding "$SA_EMAIL" \
  --project="$PROJECT_ID" --role="roles/iam.workloadIdentityUser" \
  --member="principalSet://iam.googleapis.com/projects/${PROJECT_NUM}/locations/global/workloadIdentityPools/github/attribute.repository/${REPO}"
```

---

## 3. GitHub Repository Secrets & Variables (`rbitcoin-org/libsecp521r1`)

Create a fine-grained PAT (`RUNNER_REG_PAT`) with **Administration: Read and write**
scoped ONLY to `rbitcoin-org/libsecp521r1` (so ephemeral Spot VMs can register/deregister
as self-hosted runners), then run:

```bash
export REPO="rbitcoin-org/libsecp521r1"
export PROJECT_ID="libbkcurves-ci"   # or libsecp521r1-ci
export PROJECT_NUM="$(gcloud projects describe "$PROJECT_ID" --format='value(projectNumber)')"

gh variable set GCP_PROJECT_ID --repo "$REPO" --body "$PROJECT_ID"
gh variable set GCP_REGION     --repo "$REPO" --body "us-central1"
gh variable set GCP_ZONE       --repo "$REPO" --body "us-central1-a"
gh variable set GCP_WORKLOAD_IDENTITY_PROVIDER --repo "$REPO" \
  --body "projects/${PROJECT_NUM}/locations/global/workloadIdentityPools/github/providers/github-oidc"
gh variable set GCP_SERVICE_ACCOUNT --repo "$REPO" \
  --body "libsecp521r1-ci@${PROJECT_ID}.iam.gserviceaccount.com"

# Paste your fine-grained PAT (Administration: R/W on rbitcoin-org/libsecp521r1)
gh secret set RUNNER_REG_PAT --repo "$REPO"
```

---

## 4. Recommended Branch Protection & Fork-PR Settings

```bash
# Require approval for all outside-collaborator fork PR workflows
gh api -X PUT "repos/rbitcoin-org/libsecp521r1/actions/permissions/access" \
  -f access_level=none 2>/dev/null || true

# Protect master (require PR review, no force pushes, no deletions)
gh api -X PUT "repos/rbitcoin-org/libsecp521r1/branches/master/protection" \
  --input - <<'JSON'
{
  "required_status_checks": null,
  "enforce_admins": false,
  "required_pull_request_reviews": {
    "required_approving_review_count": 1,
    "dismiss_stale_reviews": true
  },
  "restrictions": null,
  "allow_force_pushes": false,
  "allow_deletions": false
}
JSON
```
