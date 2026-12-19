"""Stage figure scripts in a private analysis tree. No input data are bundled."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
STAGES = {
  "1": "Figure1_atlas.R",
  "2": "Figure2_subtypes.R",
  "3": "Figure3_communication.R",
  "4": "Figure4_receptor_ecm.R",
  "5": "Figure5_spatial.R",
  "6": "Figure6_cd8_states.R",
  "7": "Figure7_ligand_screen.R",
  "8": "Figure8_clinical.R",
  "S1": "FigureS1_annotation.R",
  "S2": "FigureS2_analysis.R",
  "S3": "FigureS3_regulons.R",
  "S4": "FigureS4_run.R",
  "S5": "FigureS5_run.R",
  "S6": "FigureS6_run.R",
  "S7": "FigureS7_outcomes.R"
}
COMPANIONS = {
 "Figure1_render.R": [
  "1",
  "02_确认版PDF.R"
 ],
 "Figure1_atlas.R": [
  "1",
  "Figure1_原始矩阵重建.R"
 ],
 "Figure2_subtypes.R": [
  "2",
  "Figure2_完整分析与出图.R"
 ],
 "Figure3_communication.R": [
  "3",
  "Figure3_完整分析与出图.R"
 ],
 "Figure4_receptor_ecm.R": [
  "4",
  "Figure4_完整分析与出图.R"
 ],
 "Figure5_spatial.R": [
  "5",
  "Figure5_完整分析与出图.R"
 ],
 "Figure6_cd8_states.R": [
  "6",
  "Figure6_完整分析与出图.R"
 ],
 "Figure7_ligand_screen.R": [
  "7",
  "图7_原始计数至确认图.R"
 ],
 "Figure8_clinical.R": [
  "8",
  "图8_原始矩阵至确认图.R"
 ],
 "FigureS1_annotation.R": [
  "S1",
  "FigureS1_患者计数至确认图.R"
 ],
 "FigureS2_analysis.R": [
  "S2",
  "01_原始计数到确认图.R"
 ],
 "FigureS2_metadata.py": [
  "S2",
  "01_外部病例与标签.py"
 ],
 "FigureS2_counts.cpp": [
  "S2",
  "02_提取外部计数.cpp"
 ],
 "FigureS2_plot.R": [
  "S2",
  "02_plots拼图与独立面板.R"
 ],
 "FigureS2_extract.py": [
  "S2",
  "02b_从完整矩阵提取.py"
 ],
 "FigureS2_deduplicate.py": [
  "S2",
  "公开队列元数据去重预核对.py"
 ],
 "FigureS3_regulons.R": [
  "S3",
  "01_原始计数到确认图.R"
 ],
 "FigureS3_plot.R": [
  "S3",
  "02_plots拼图与独立面板.R"
 ],
 "FigureS3_verify.R": [
  "S3",
  "06_实测值复核.R"
 ],
 "FigureS4_download.py": [
  "S4",
  "00_下载外部数据.py"
 ],
 "FigureS4_demultiplex.R": [
  "S4",
  "01_小鼠标签拆分.R"
 ],
 "FigureS4_projection.R": [
  "S4",
  "02_重建患者表达和投影权重.R"
 ],
 "FigureS4_induction.R": [
  "S4",
  "03_人肺刺激与患者投影.R"
 ],
 "FigureS4_knockout.R": [
  "S4",
  "04_基因缺失与基质程序.R"
 ],
 "FigureS4_plot.R": [
  "S4",
  "05_plots拼图与独立面板.R"
 ],
 "FigureS4_run.R": [
  "S4",
  "复现图S4.R"
 ],
 "FigureS5_segment.py": [
  "S5",
  "01_原始空间与配对标签.py"
 ],
 "FigureS5_proximity.R": [
  "S5",
  "02_基质与克隆内分区比较.R"
 ],
 "FigureS5_fields.R": [
  "S5",
  "03_按跨区标签覆盖选视野.R"
 ],
 "FigureS5_outlines.py": [
  "S5",
  "04_真实细胞轮廓.py"
 ],
 "FigureS5_plot.R": [
  "S5",
  "05_plots拼图与独立面板.R"
 ],
 "FigureS5_validate.py": [
  "S5",
  "06_独立checks.py"
 ],
 "FigureS5_run.R": [
  "S5",
  "复现图S5.R"
 ],
 "FigureS6_sorted_cells.py": [
  "S6",
  "00_新取人肺癌分选参照.py"
 ],
 "FigureS6_stimulation.R": [
  "S6",
  "00a_人源刺激参照.R"
 ],
 "FigureS6_match.R": [
  "S6",
  "00b_T1匹配和计数.R"
 ],
 "FigureS6_extract.py": [
  "S6",
  "01_GSE243013重提取.py"
 ],
 "FigureS6_counts.cpp": [
  "S6",
  "01_顺序读取公开矩阵.cpp"
 ],
 "FigureS6_reference.R": [
  "S6",
  "02_NSCLC患者内分选参照.R"
 ],
 "FigureS6_signatures.R": [
  "S6",
  "03_参考锁定与统计工具.R"
 ],
 "FigureS6_project.R": [
  "S6",
  "04_肺腺癌患者内转录状态.R"
 ],
 "FigureS6_external.R": [
  "S6",
  "05_外部CD8独立checks.R"
 ],
 "FigureS6_phenotypes.R": [
  "S6",
  "06_ITGB1检出细胞内部的耗竭分型.R"
 ],
 "FigureS6_triplets.R": [
  "S6",
  "07_同患者三种状态等深度比较.R"
 ],
 "FigureS6_plot.R": [
  "S6",
  "08_S6紧凑拼图.R"
 ],
 "FigureS6_verify.py": [
  "S6",
  "09_独立检查.py"
 ],
 "FigureS6_settings.R": [
  "S6",
  "公共设置.R"
 ],
 "FigureS6_environment.R": [
  "S6",
  "基础环境.R"
 ],
 "FigureS6_run.R": [
  "S6",
  "复现补充图S6.R"
 ],
 "FigureS7_outcomes.R": [
  "S7",
  "FigureS7_临床预后与持久疾病控制.R"
 ]
}
SUBDIR = {"1":"reconstruction","3":"response","4":"receptor","5":"spatial","7":"ligands","8":"bulk"}


def verify():
    for item in (HERE / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        digest, name = item.split("  ", 1)
        data = (HERE / name).read_bytes().replace(b"\r\n", b"\n")
        if hashlib.sha256(data).hexdigest() != digest:
            raise SystemExit("Integrity check failed for " + name)
    print("All distributed analysis sources match the published checksums.")


def stage(root):
    for key in STAGES:
        for leaf in ("tables","scripts/inputs"):
            (root/"results"/("Figure"+key)/leaf).mkdir(parents=True,exist_ok=True)
        space = root/"analysis"/("supplement" if key.startswith("S") else "")/("Figure"+key)
        for leaf in ("tables","cache","checks"):
            (space/SUBDIR.get(key,"")/leaf).mkdir(parents=True,exist_ok=True)
        space.mkdir(parents=True,exist_ok=True)
    for name,(key,filename) in COMPANIONS.items():
        target = root/"results"/("Figure"+key)/"scripts"/filename
        if target.exists() and target.read_bytes()!=(HERE/name).read_bytes():
            raise SystemExit("Staged code differs. Review local changes before restaging.")
        if not target.exists():
            shutil.copyfile(HERE/name,target)
    for leaf in ("sc","spatial","geo","clinical","clinical_extra","survival","response","immunotherapy"):
        (root/"inputs"/leaf).mkdir(parents=True,exist_ok=True)
    (root/"analysis"/"shared").mkdir(exist_ok=True)
    (root/"analysis"/"Figure3"/"networks"/"网络").mkdir(parents=True,exist_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=["verify","prepare",*STAGES])
    args=parser.parse_args()
    verify()
    if args.action=="verify":
        return
    if not os.environ.get("LUAD_ROOT"):
        raise SystemExit("Set LUAD_ROOT to a separate private analysis tree.")
    root=Path(os.environ["LUAD_ROOT"]).resolve()
    if root==HERE or HERE in root.parents or root in HERE.parents:
        raise SystemExit("Keep the data tree separate from the code checkout.")
    stage(root)
    if args.action=="prepare":
        print("Analysis layout prepared. No study data copied.")
        return
    key=args.action
    if not shutil.which("Rscript"):
        raise SystemExit("Rscript is required.")
    env=dict(os.environ,LUAD_ROOT=str(root),PYTHONIOENCODING="utf-8")
    for name in ("S2_PYTHON","S5_PYTHON","S6_PYTHON","S6_RENDER_PYTHON"):
        env.setdefault(name,sys.executable)
    name="Figure"+key
    work=root/"results"/name
    if key.startswith("S"):
        env.update({key+"_HOME":str(work),key+"_PROJECT":str(root)})
    if key=="1" and not (root/"inputs/sc/patients.csv").is_file():
        raise SystemExit("Missing single-cell manifest.")
    if key=="3" and not (root/"inputs/spatial/sections.csv").is_file():
        raise SystemExit("Missing independent spatial manifest.")
    entry=HERE/STAGES[key]
    print("Running " + name + ". Detailed logs remain private.",flush=True)
    with (work/"run.log").open("wb") as log:
        proc=subprocess.run(["Rscript","--vanilla",str(entry)],cwd=work,env=env,stdout=log,stderr=subprocess.STDOUT)
    if proc.returncode:
        raise SystemExit(name+" stopped. Review the private run log and required inputs.")
    print(name+" completed.")


if __name__=="__main__":
    main()

