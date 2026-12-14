#!/usr/bin/env python3
"""validate_design.py — design JSON(design v2)校验与展开清单。

用法:
    python src/common/util/validate_design.py <design.json>

做什么:
    1. 形状校验:design v2 唯一合法(groups 平铺全局、comparisons 按组织
       嵌套、顶层 overlap/tests);旧逐组织平铺形状拒收。
    2. 打印派生对比清单(对比名 → <参照组>_vs_<检验组>,含 tissue/coding/
       control/test)。
    3. 打印 overlap 展开清单(analysis → 成员 → 来源条目),成员不是本
       design 派生对比时报错并列出全部合法派生名。

退出码:0 = 通过;1 = 校验失败(错误信息在 stderr)。
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..", "..", "..")))
from src.common.util.MetaUtil import (design_derived_entries,  # noqa: E402
                                      load_json_no_dup_keys,
                                      normalize_design)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description="design JSON(design v2)校验与派生/overlap 展开清单")
    ap.add_argument("design", help="design JSON 文件(design v2 形状)")
    args = ap.parse_args(argv)

    try:
        design = load_json_no_dup_keys(args.design)
        design = (design.get("design", design)
                  if isinstance(design, dict) else design)
        shape = normalize_design(design)
        derived = design_derived_entries(design)
    except ValueError as e:
        print(f"[FAIL] {e}", file=sys.stderr)
        return 1

    print(f"[OK] design v2 形状通过: {args.design}")
    print(f"\n== 派生对比清单({len(derived)} 条)==")
    for name in sorted(derived):
        e = derived[name]
        print(f"  {name}"
              f"\n      tissue={e['tissue']} comparison={e['comparison']}"
              f" coding={e['coding']}"
              f" control={e.get('control')} test={e.get('test')}"
              f" groups={e.get('groups')}")

    print(f"\n== overlap 展开({len(shape.overlap)} 个分析)==")
    for analysis, members in shape.overlap.items():
        print(f"  {analysis}: {len(members)} 成员")
        for m in members:
            src = derived.get(m)
            if src is None:
                print(f"[FAIL] {analysis}: 成员 {m} 不是本 design 的派生对比",
                      file=sys.stderr)
                return 1
            print(f"    {m}  <- {src['tissue']}/{src['comparison']}"
                  f" ({src['coding']})")
    print("\n[PASS] overlap 成员全部解析为派生对比")
    return 0


if __name__ == "__main__":
    sys.exit(main())
