using System;
using System.Collections.Generic;
using System.Linq;

namespace LinkageKinematics
{
    /// <summary>
    /// 名前付き座標系の親子ツリー。各座標系は親から見た変換 T_parent_child を保持し、
    /// 任意の 2 座標系間の変換や点・ベクトルの座標変換を行う。
    /// </summary>
    public sealed class FrameTree
    {
        private sealed class Node
        {
            public string Parent;
            public Transform Local;
        }

        private readonly Dictionary<string, Node> _nodes = new Dictionary<string, Node>();

        /// <summary>ルート座標系の名前</summary>
        public string Root { get; }

        /// <summary>ルート座標系名を指定して生成する。</summary>
        public FrameTree(string rootName = "world")
        {
            if (string.IsNullOrEmpty(rootName)) throw new ArgumentException("ルート名が空です。", nameof(rootName));
            Root = rootName;
            _nodes[rootName] = new Node { Parent = null, Local = Transform.Identity };
        }

        /// <summary>座標系が存在すれば true。</summary>
        public bool Contains(string name) => name != null && _nodes.ContainsKey(name);

        /// <summary>登録済み座標系名の一覧</summary>
        public IEnumerable<string> Names => _nodes.Keys;

        /// <summary>座標系を追加する。parentToChild は T_parent_child。</summary>
        public FrameTree Add(string name, string parent, Transform parentToChild)
        {
            if (string.IsNullOrEmpty(name)) throw new ArgumentException("座標系名が空です。", nameof(name));
            if (_nodes.ContainsKey(name)) throw new ArgumentException($"座標系 '{name}' は既に存在します。", nameof(name));
            if (!Contains(parent)) throw new KeyNotFoundException($"親座標系 '{parent}' がありません。");
            _nodes[name] = new Node { Parent = parent, Local = parentToChild };
            return this;
        }

        /// <summary>親から見た変換 T_parent_child を更新する（関節角変化など）。</summary>
        public void SetLocal(string name, Transform parentToChild)
        {
            var n = Get(name);
            if (n.Parent == null) throw new InvalidOperationException("ルート座標系の変換は変更できません。");
            n.Local = parentToChild;
        }

        /// <summary>親から見た変換 T_parent_child</summary>
        public Transform GetLocal(string name) => Get(name).Local;

        /// <summary>親座標系名（ルートは null）</summary>
        public string GetParent(string name) => Get(name).Parent;

        /// <summary>子座標系名の一覧</summary>
        public IEnumerable<string> GetChildren(string name)
        {
            Get(name);
            return _nodes.Where(kv => kv.Value.Parent == name).Select(kv => kv.Key);
        }

        /// <summary>ルートから見た変換 T_root_name</summary>
        public Transform GetWorld(string name)
        {
            Transform t = Transform.Identity;
            string cur = name;
            while (true)
            {
                var n = Get(cur);
                if (n.Parent == null) return t;
                t = n.Local * t;
                cur = n.Parent;
            }
        }

        /// <summary>座標系 from から見た座標系 to の変換 T_from_to</summary>
        public Transform GetTransform(string from, string to) => Transform.Relative(GetWorld(from), GetWorld(to));

        /// <summary>sourceFrame で表した点を targetFrame で表す。</summary>
        public Vec3 ConvertPoint(Vec3 p, string sourceFrame, string targetFrame) =>
            GetTransform(targetFrame, sourceFrame).TransformPoint(p);

        /// <summary>sourceFrame で表した方向ベクトルを targetFrame で表す。</summary>
        public Vec3 ConvertVector(Vec3 v, string sourceFrame, string targetFrame) =>
            GetTransform(targetFrame, sourceFrame).TransformVector(v);

        private Node Get(string name)
        {
            if (name == null || !_nodes.TryGetValue(name, out var n))
                throw new KeyNotFoundException($"座標系 '{name}' がありません。");
            return n;
        }
    }
}
