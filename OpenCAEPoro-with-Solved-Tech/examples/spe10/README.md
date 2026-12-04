# SPE10算例

原始输入来自固定上游版本的[examples/spe10](https://github.com/OpenCAEPlus/OpenCAEPoro/tree/d832178b90a469c8ff5f6ba52c5868175deb7df5/examples/spe10)。准备脚本将完整算例取到`work/source/examples/spe10/`。三路线测试归档中的`spe10.data`以及`poro.inc`、`permx.inc`、`permy.inc`、`permz.inc`、`pvt.inc`、`scal.inc`与该提交对应文件逐一相同。

原网格为60×220×85。`--factors`指定每个方向的细化倍数，`--method`选择FIM或IMPEC，`--steps`给出TSTEP的模拟天数。属性继承自父单元，井位映射到细网格，射孔覆盖细化后的对应层。脚本写出数据卡和包含文件，运行时由OpenCAEPoro装配矩阵和右端项。

```bash
python3 scripts/prepare_spe10.py work/source/examples/spe10 work/inputs/fim-short \
  --method FIM --factors 1 2 3 4 5 --steps '3*0.001'
bash scripts/run-spe10.sh fim-cpr work/inputs/fim-short/r1 work/runs/r1-short
```

以上使用3个0.001天的调度间隔。使用`--steps 1`生成1天连续模拟，使用`--steps original`保留原始调度。每一组输入写入新的目录。网格单元总数随r³增长，可用`--factors 1`单独准备r1。
