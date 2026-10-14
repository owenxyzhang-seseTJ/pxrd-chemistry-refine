# PXRD Chemistry Refine

面向柔性 MOF、配位聚合物及活化/吸附相的 Codex skill：从完整配体出发比较 PXRD 候选，执行化学约束精修，并区分优选模型与唯一结构解。

核心原则：较低 Rwp 只有在连接关系、完整配体、刚性片段及金属配位合理时才有意义。周期像不同的同一原子标签不能当成同一个配体分子。

## 使用

将 `skills/pxrd-chemistry-refine` 复制到 Codex 的 skills 目录，然后调用：

> 使用 $pxrd-chemistry-refine 比较两种真空相模型，检查两种完整配体是否共同配位，并对更合理的模型进一步精修。

依赖：Python 3.10+；`pip install -r requirements.txt`。GSAS-II 需单独安装且具备可用二进制；脚本不会下载或配置它。

```bash
python skills/pxrd-chemistry-refine/scripts/audit_structure.py model.cif --spec audit-spec.json --output audit.json
python skills/pxrd-chemistry-refine/scripts/profile_metrics.py profile.csv --output metrics.json
python skills/pxrd-chemistry-refine/scripts/gsas_fit.py manifest.json --output-dir fit-runs
python -m unittest discover -s tests -v
```

结构审计接受身份明确、全占有的 P1 CIF。审计清单用原子标签声明完整配体、预期键、刚性片段和金属供体；示例见 skill 的 `references/input-contract.md`。它检查声明的连接，不把距离猜测当成已知拓扑。未知拓扑先由完整源结构和化学知识确定，再分别审计候选。

输出是通用分析工具，不附任何实验数据。精修脚本提供统一峰形比较以及固定坐标的晶胞/零点精修；它不是自动从粉末数据唯一解结构的黑箱。详见 [工作流](skills/pxrd-chemistry-refine/SKILL.md) 和 [经验总结](skills/pxrd-chemistry-refine/references/lessons.md)。

## 验证范围

8 项合成科学边界测试覆盖：周期配体像计数、拉长的连接键、遗漏配体原子、偏斜晶胞的真实最短像、刚体旋转与内部应变、正确拟合、缺失计算峰、非法权重/坐标轴。发布前已在本地 GSAS-II 上运行背景/峰形/PO、零点、晶胞三阶段真实数据检查，并确认原子坐标固定到 CIF 导出精度；该检查使用的私人数据与输出未纳入仓库。GitHub Actions 运行合成测试，不安装 GSAS-II，不执行实验数据拟合。
