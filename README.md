================================================================================
BRAIN-TUMOR-CASCADE
================================================================================

Two-stage brain tumor classification from MRI slices. A detector trained on
one dataset and a typer trained on another, composed only at inference, so that
neither stage can learn to recognize its data source instead of pathology.

This is a PERSONAL PROJECT and NOT MEDICAL ADVICE. DO NOT USE AS A DIAGNOSTIC TOOL. 

MATLAB R2025a. See SETUP.txt for toolbox and dataset installation.

    Stage 1   detector   tumor vs none                    trained on Buda
    Stage 2   typer      meningioma / glioma / pituitary   trained on Cheng
    Cascade   detector gates typer, one calibrated threshold

Results, patient-level 95% bootstrap intervals:

    typing        balanced accuracy               0.908  [0.881, 0.932]
    detection     ROC-AUC                         0.961  [0.946, 0.974]
    detection     sensitivity at 95% specificity  0.865
    cross-source detection sensitivity            0.668
    end-to-end                                    0.613
    
Typer is referred to here as T, detector as D.

Snippets of sample MATLAB code that you can use to demonstrate the capabilities of the detector are given below. 
They are meant to be executed within a MATLAB console. See QUICK START for more details.

Code is not commented. 

--------------------------------------------------------------------------------
CONTENTS
--------------------------------------------------------------------------------

  1. Why two stages
  2. Quick start
  3. The pipeline, script by script
  4. Using the code directly
  5. Repository layout
  6. What is committed and why
  7. Reproducing a published number
  8. Extending the project
  9. Documentation index


--------------------------------------------------------------------------------
1. WHY TWO STAGES
--------------------------------------------------------------------------------

No public dataset has tumor-free slices, multiple tumor types, and patient
identifiers together. Cheng has three tumor types but every slice contains a
tumor. Buda has tumor-free slices but only low-grade glioma.

Merging them makes source a near-perfect proxy for class:

    class         Cheng    Buda
    ----------    -----    ----
    none          0        all
    meningioma    all      0
    pituitary     all      0
    glioma        some     some

Three of four classes are decided by which repository the image came from. A
classifier trained to predict DATASET from the image, with tumor labels
discarded, reaches 97.8% accuracy. So each stage is trained on one source only, and they are joined at inference.
Each of the detector and typer can never learn to discriminate based on source because they only ever see elements of their own dataset

--------------------------------------------------------------------------------
2. QUICK START
--------------------------------------------------------------------------------

Datasets are not bundled. Cheng downloads automatically via fetch_cheng
below. Buda must be downloaded manually from Kaggle before you start:

    https://www.kaggle.com/datasets/mateuszbuda/lgg-mri-segmentation

  - Free Kaggle account, about 800 MB.
  - The archive contains kaggle_3m TWICE, nested inside itself. Both copies
    hold all 110 TCGA_* folders. Point paths.json at the OUTER one and delete
    the nested copy. Mixing them WILL create duplicate patient identities.
  - The "buda" key must point at the directory that directly contains the
    TCGA_* folders.

BraTS is optional and not used by the default pipeline. Full details for all
three datasets, including the verification snippet, are in SETUP.txt PART 5.

If you would like to use BraTS, see https://www.synapse.org/Synapse:syn51156910/wiki/627000 for the dataset. Abide by their T&C and use guidelines.

Assumes the toolboxes and datasets from SETUP.txt are in place.

    cd <repository root>
    setup                       creates config/paths.json, then stops

Edit config/paths.json to point at your data, then:

    setup                       five status lines plus a GPU line
    fetch_cheng                 downloads and verifies Cheng, about 880 MB
    make_fixtures               builds committed test fixtures
    runtests("tests")           ten tests, all should pass
    s01_build_manifest          builds and freezes the index
    verify_index                gate: fold invariant must report ok
    s02_cache_images            harmonizes once, about 2.5 minutes
    so4_cache_features          extracts frozen features, about 70 seconds

Everything after this point are experiments.

If you want to see what the project does without reading further, run s60_demo_all.

This twelve-section guided tour takes 3-5 mins with no training time or substantial compute required. Each
section prints what it is demonstrating before it prints results.

--------------------------------------------------------------------------------
3. HOW TO EXECUTE THE FULL PIPELINE
--------------------------------------------------------------------------------

Run in order the first time. After that any script can be re-run on its own,
because each stage writes an artefact that is read by the next.

  s01_build_manifest
      Reads both datasets, writes index/manifest_*.csv and a frozen fold
      assignment. Assigns folds by PATIENT and throws if any patient would
      span folds. Run this only once as it cannot overwrite an existing fold file.

  s02_cache_images
      Runs every slice through the shared preprocessing path and caches the
      result as packed uint8. Prints a SHA-256 per cache so two machines can
      confirm identical preprocessing.

  s04_cache_features
      One forward pass through frozen ResNet-18, caching 512-D pool5
      activations. Makes every later SVM experiment into a table lookup to save compute.

  s03_confound_probes
      Measures the confounds before any model is trained. Slice-position AUC
      before and after matching, and dataset separability.

  s10_stage1_detector    tiers D0 and D1 on Buda
  s20_stage2_typer       tiers T0 and T1 on Cheng
      Majority baseline and hand-crafted features into an SVM.

  s21_depth_selection        CNN unfreeze depth for the typer
  s22_depth_selection_buda   the same for the detector
      Four depths evaluated on the validation fold, winner retrained and
      reported on test.

  s25_intervals
      Patient-level bootstrap intervals for every tier, from saved runs.

  s30_cascade
      Trains both stages per fold, calibrates the threshold on the detector's
      validation fold, and runs evaluations E1 through E4. About 25 minutes on a decent laptop GPU.

  s40_controls
      Label permutation and masked-brain controls.

  s45_gradcam
      Grad-CAM localisation against the annotated tumor masks, with per-slice
      chance baselines.

  s50_report_all
      Regenerates every figure and table from saved run directories. No
      retraining.

  s60_demo_all
      The guided tour.


--------------------------------------------------------------------------------
4. USING THE CODE DIRECTLY
--------------------------------------------------------------------------------

GET A SPLIT

    cfg = bt.io.defaultConfig();
    [X, y, patient, info] = bt.data.assembleSplit("cheng", 1, "train", ...
        K = cfg.K, Config = cfg);

  X is 224 x 224 x N uint8, y a categorical, patient the grouping vector.
  info carries the manifest rows, the quality-filter report, and counts.

  For stage 1, add position matching and binary labels:

    [X, y, patient, info] = bt.data.assembleSplit("buda", 1, "train", ...
        K = cfg.K, MatchSlices = true, Binarize = true, Config = cfg);

  Roles are "train", "val", "test", or "all". For test fold f the validation
  fold is f-1 wrapping, and train is the rest.

FIT AND EVALUATE A MODEL

    m  = bt.models.MajorityModel();
    m  = fit(m, X, y);
    sc = predict(m, Xtest);
    M  = bt.eval.metrics(ytest, sc, m.ClassNames);

  Every tier implements the same fit/predict pair, so they are
  interchangeable. Models return SCORES, not labels; thresholding is the
  caller's job.

  Feature-based tiers take manifest row indices instead of images, because
  their features are precomputed:

    lk = bt.feat.cachedLookup("cheng");
    m  = bt.models.FeatureSvmModel(lk, ...
             struct("KernelFunction","rbf","KernelScale",31,"BoxConstraint",10));
    m  = fit(m, info.rows, y);

RUN CROSS-VALIDATION

    r = bt.experiment.runCV(@() bt.models.FeatureSvmModel(lk), "cheng", ...
            K = 5, NumSeeds = 1, Tag = "my_experiment");

  Takes a factory handle so each fold gets a fresh model. Writes a timestamped
  run directory with per-fold models, scores, labels, patient vectors, metrics
  and the config.

SEARCH HYPERPARAMETERS

    [best, tbl] = bt.experiment.gridSearch( ...
        @(hp) bt.models.FeatureSvmModel(lk, hp), "cheng", ...
        KernelScale = [8 16 31 62 124], BoxConstraint = [0.1 1 10 100]);

  Selects on the VALIDATION fold. Warns if the winner sits at a grid edge.

CONFIDENCE INTERVALS

    [lo, hi] = bt.eval.bootstrapCI(@(a,b) f(a,b,cn), y, scores, patient, ...
                   N = 2000);

  Resamples PATIENTS, not slices, because slices within a patient are
  near-duplicates.


--------------------------------------------------------------------------------
5. REPOSITORY LAYOUT
--------------------------------------------------------------------------------

    +bt/
      +io/          paths, hashing, caches, run directories
      +prep/        brain mask, crop, harmonise
      +data/        loaders, manifest, splitting, matching, filtering
      +feat/        hand-crafted and backbone features
      +models/      Model hierarchy, freezeExcept, Cascade
      +eval/        metrics, bootstrap, McNemar, Grad-CAM
      +ctrl/        the negative controls
      +experiment/  runCV, gridSearch

    config/         paths.template.json  (paths.json is gitignored)
    index/          manifests, frozen folds, dataset provenance
    scripts/        s01 through s60
    tests/          unit tests and committed fixtures
    tools/          fetch_cheng, make_fixtures, verify_index
    data/           gitignored
    runs/           gitignored

+prep knows nothing about datasets, which is what lets one preprocessing path serve three loaders.

--------------------------------------------------------------------------------
6. WHAT IS COMMITTED AND WHY
--------------------------------------------------------------------------------

    index/sources.json            DOIs, licences, retrieval dates, hashes
    index/manifest_*.csv          one row per slice, about 1.7 MB
    index/folds_v3.csv            patient to fold, FROZEN
    tests/fixtures/               about 20 MB, runs tests without any download

No imaging data. GitHub limits are 100 MB per file and roughly 1 GB per
repository, and git stores every version of a binary in full.

THE FOLD FILE IS THE MOST IMPORTANT ARTEFACT HERE. It is frozen: bump the
version, never edit it. If someone regenerates folds with a different seed,
every earlier result silently becomes incomparable and at no point will you be warned about this.

--------------------------------------------------------------------------------
7. REPRODUCING A PUBLISHED NUMBER
--------------------------------------------------------------------------------

Every run writes its own timestamped directory containing results.mat,
per_run.csv and config.mat. To regenerate the tables and figures without
retraining anything:

    edit scripts/s50_report_all.m      set the run directory names
    s50_report_all

To retrain a tier from scratch, the seed and configuration are in that run's
config.mat and the fold assignment is committed, so the result is determined.

To confirm your preprocessing matches, compare the cache SHA-256 printed by
s02_cache_images.


--------------------------------------------------------------------------------
8. EXTENDING THE PROJECT
--------------------------------------------------------------------------------

ADDING A DATASET

  1. Write bt.data.load<Name> returning the manifest schema. Copy loadBuda as
     a template.
  2. Add a branch to bt.data.readSlice if the file format is new.
  3. Add the source name to the Sources list in s01_build_manifest.

Nothing else changes. bt.data.loadBraTS exists as proof: it was written,
unit-tested against synthetic phantoms, and left in place when BraTS was
dropped for compute reasons.

ADDING A MODEL

  Subclass bt.models.Model and implement fit and predict. Return scores, one
  column per class, and set ClassNames from the fitted model rather than
  assuming an ordering.

CHANGING PREPROCESSING

  Read PART 6 of INSTRUCTIONS.txt first. bt.prep.harmonize must not contain
  per-dataset branches: an "if source == ..." there silently makes the
  cross-source evaluation measure your own code instead of the data. Channel
  selection is a config parameter, not a branch, for exactly this reason.

  After changing anything in +bt/+prep, rebuild the manifest at a new version
  and re-cache. Fold assignment will not move, because it depends only on
  patient and class.

Key references:

    Yagis E, et al. Effect of data leakage in brain MRI classification using
    2D convolutional neural networks. Scientific Reports 11:22544, 2021.

    Cheng J, et al. Enhanced performance of brain tumor classification via
    tumor region augmentation and partition. PLoS ONE 10(10):e0140381, 2015.

    Buda M, Saha A, Mazurowski MA. Association of genomic subtypes of
    lower-grade gliomas with shape features automatically extracted by a deep
    learning algorithm. Computers in Biology and Medicine 109, 2019.

    He K, et al. Deep Residual Learning for Image Recognition. CVPR 2016.

    Selvaraju RR, et al. Grad-CAM: Visual Explanations from Deep Networks via
    Gradient-based Localization. ICCV 2017.


--------------------------------------------------------------------------------

Once again I would like to state that this is NOT a clinical tool. See PART 6 of LICENSE.

================================================================================
